import os
import shutil
import tempfile
from contextlib import ExitStack, contextmanager
from enum import StrEnum
from pathlib import Path
from typing import Any, Literal, Sequence, Tuple
import bpy
import numpy as np
import numpy.typing as npt
from mathutils import Vector
from mathutils.bvhtree import BVHTree
from tqdm.auto import tqdm
from .. import assets, framing
from .. import viewpoint as _viewpoint
from ..assets.template import find_startup
from ..blender import utils as blender_utils
from ..entities.base import MolecularEntity
from ..session import get_session
from ..ui import addon
from ..utils import _UNSET, Unset, suppress_stdout, temp_override_properties
from .camera import Camera, Viewpoint
from .compositor import (
    CompositorTree,
    _pixel_size,
    add_view_layer_aov,
    setup_compositor,
)
from .engines import EEVEE, Cycles
from .recorder import _ANIMATION_FORMATS, FrameRecorder, _resolve_format, _write_gif
from .timeline import Timeline
from .world import WorldTree

try:
    from IPython.display import Image, Video
except ImportError:
    Image = None
    Video = None


class ViewTransform(StrEnum):
    STANDARD = "Standard"
    KHRONOS = "Khronos PBR Neutral"
    AGX = "AgX"
    FILMIC = "Filmic"
    FILMIC_LOG = "Filmic Log"
    FALSE_COLOR = "False Color"
    RAW = "Raw"

    @classmethod
    def _missing_(cls, value: object) -> "ViewTransform | None":
        # called only when the exact-value lookup fails; allow the full name or the
        # short enum name, case-insensitively (e.g. "agx", "filmic_log")
        if isinstance(value, str):
            key = value.strip().lower()
            for member in cls:
                if key in (member.value.lower(), member.name.lower()):
                    return member
        return None


_RENDER_ENGINES = Literal["EEVEE", "CYCLES"]

# still-image formats Blender can write - its image enum, minus FFMPEG which
# is the video writer
_IMAGE_FORMATS = Literal[
    "PNG",
    "JPEG",
    "JPEG2000",
    "AVIF",
    "WEBP",
    "BMP",
    "IRIS",
    "CINEON",
    "DPX",
    "HDR",
    "TARGA",
    "TARGA_RAW",
    "TIFF",
    "OPEN_EXR",
    "OPEN_EXR_MULTILAYER",
]

# the template loaded when nothing else is asked for and there is nothing to lose
_DEFAULT_TEMPLATE = "Molecular Nodes"


# render passes commonly needed for compositor effects, mapped to the
# `bpy.types.ViewLayer` toggle that enables each one
RENDER_PASSES = {
    "combined": "use_pass_combined",
    "z": "use_pass_z",
    "mist": "use_pass_mist",
    "normal": "use_pass_normal",
    "position": "use_pass_position",
    "vector": "use_pass_vector",
    "diffuse_color": "use_pass_diffuse_color",
    "emit": "use_pass_emit",
    "environment": "use_pass_environment",
    "ambient_occlusion": "use_pass_ambient_occlusion",
    "shadow": "use_pass_shadow",
}

# still-image formats that IPython can embed inline, mapped to the format
# name expected by IPython.display.Image
_IPYTHON_IMAGE_FORMATS = {"PNG": "png", "JPEG": "jpeg"}


@contextmanager
def _restore_frame(scene: bpy.types.Scene):
    """Restore the scene's current frame (via ``frame_set``, so animation data
    is re-evaluated) on exit."""
    original = scene.frame_current
    try:
        yield
    finally:
        scene.frame_set(original)


def _sample_cap_overrides(scene: bpy.types.Scene) -> list[tuple[Any, str, Any]]:
    """
    Temporary overrides capping the render samples at ``MN_MAX_RENDER_SAMPLES``.

    For builds that only need renders to run, not to look good (such as building
    the docs on CI), the environment variable caps the samples of every render
    from the Canvas, whatever the engine settings say. Unset, nothing changes.
    """
    cap = os.environ.get("MN_MAX_RENDER_SAMPLES")
    if not cap:
        return []
    cap = int(cap)
    cycles: Any = scene.cycles
    eevee: Any = scene.eevee
    return [
        (cycles, "samples", min(cycles.samples, cap)),
        (eevee, "taa_render_samples", min(eevee.taa_render_samples, cap)),
    ]


@contextmanager
def _render_progress(total: int, desc: str):
    """Show a tqdm progress bar driven by the ``render_write`` handler, which
    fires once per frame written during an animation render."""
    bar = tqdm(total=total, desc=desc)

    def _on_frame_write(*args) -> None:
        bar.update(1)

    bpy.app.handlers.render_write.append(_on_frame_write)
    try:
        yield
    finally:
        bpy.app.handlers.render_write.remove(_on_frame_write)
        bar.close()


class Canvas:
    """
    High-level render controller for Blender scenes.

    Canvas configures the active Blender scene for Molecular Nodes renders
    (engine, resolution, transparency, color management), exposes convenient
    properties for common render settings, and provides helpers to point the
    camera at objects/views and render stills or animations.

    Parameters
    ----------
    engine : EEVEE | Cycles | str, default "EEVEE"
        Render engine to use. Accepts an instance of ``mn.scene.EEVEE`` or
        ``mn.scene.Cycles``, or a case-insensitive string: ``"EEVEE"`` or
        ``"CYCLES"``.
    resolution : tuple[int, int], default (1280, 720)
        Output resolution in pixels as ``(width, height)``.
    transparent : bool, default False
        When ``True``, renders use a transparent film (alpha background).
    view_transform : ViewTransform | str | None, optional
        Color-management view transform, e.g. ``"Standard"`` so colors render as
        specified. Left out, the scene's setting (AgX in the preset) is kept.
    background : tuple[float, float, float, float] | None, optional
        World background color as RGBA in the range [0, 1]. Left out, the
        preset's background is kept.
    template : pathlib.Path | str | None, optional
        Scene template to load. If a string is provided it can be either the
        name of an installed Blender app template (e.g. ``"Molecular Nodes"``),
        or a path to a ``.blend`` file. A template given here is always loaded,
        replacing whatever is in the scene. Left out, the "Molecular Nodes"
        preset is loaded only when the scene holds no molecules, so that
        re-running ``mn.Canvas()`` - as a notebook cell does - binds to the
        scene instead of wiping the work in it. ``None`` binds without loading
        anything. Use [](`~mn.Canvas.load_preset`) to reload a preset deliberately.
    look : str | None, optional
        Color-management look (contrast preset), or ``None`` for no look. Valid
        names depend on the view transform, whose prefix (``"AgX - "``) can be left
        out. Left out altogether, the look is whatever
        ``view_transform`` leaves it as.

    Attributes
    ----------
    scene : bpy.types.Scene
        The active Blender scene.
    camera : molecularnodes.scene.camera.Camera
        Convenience camera controller bound to the active scene camera.
    engine : EEVEE | Cycles
        The configured render engine object.
    resolution : tuple[int, int]
        Current render resolution in pixels.
    transparent : bool
        Whether the film background is transparent.
    fps : float
        Frames per second for animation output.
    frame_start : int
        Start frame of the scene range.
    frame_end : int
        End frame of the scene range.
    background : tuple[float, float, float, float]
        World background color as RGBA in the range [0, 1].
    view_transform : {"Standard", "Khronos PBR Neutral", "AgX", "Filmic", "Filmic Log", "False Color", "Raw"}
        Active view transform for color management.
    compositor : molecularnodes.scene.compositor.CompositorTree
        Builder for the scene compositor node tree (post-processing effects).
    world : molecularnodes.scene.world.WorldTree
        Builder for the world shader node tree (lighting and background).
    samples : int
        Render sample count on the active engine.
    frame : int
        Current scene frame.
    frame_range : tuple[int, int]
        Scene ``(frame_start, frame_end)``.
    render_scale : int
        Render resolution percentage (100 = full).
    exposure : float
        Color-management exposure.
    gamma : float
        Color-management gamma.
    look : str
        Color-management look (contrast preset).
    passes : list[str]
        Enabled render passes (see :data:`RENDER_PASSES`).

    Examples
    --------
    Create a canvas and render a snapshot with a transparent background::

        import molecularnodes as mn
        cv = mn.Canvas(engine="CYCLES", resolution=(800, 800), transparent=True)
        cv.snapshot("frame.png")

    See Also
    --------
    molecularnodes.scene.engines.EEVEE : Render engine configuration for EEVEE.
    molecularnodes.scene.engines.Cycles : Render engine configuration for Cycles.
    molecularnodes.scene.camera.Camera : Camera controller used by Canvas.
    """

    def __init__(
        self,
        engine: EEVEE | Cycles | _RENDER_ENGINES = "EEVEE",
        resolution=(1280, 720),
        transparent: bool = False,
        view_transform: ViewTransform | str | None = None,
        background: Tuple[float, float, float, float] | None = None,
        template: Path | str | None | Unset = _UNSET,
        look: str | None | Unset = _UNSET,
    ) -> None:
        """
        Initialize a Canvas and prepare the Blender scene.

        Parameters
        ----------
        engine : EEVEE | Cycles | str, default "EEVEE"
            Render engine configuration or engine name.
        resolution : tuple[int, int], default (1280, 720)
            Output resolution in pixels as ``(width, height)``.
        transparent : bool, default False
            Enable a transparent film (alpha background) when ``True``.
        view_transform : ViewTransform | str | None, optional
            Color-management view transform; left out, the scene's is kept.
        background : tuple[float, float, float, float] | None, optional
            World background color as RGBA; left out, the preset's is kept.
        template : pathlib.Path | str | None | Unset, optional
            Scene template name or path to a ``.blend`` file, always loaded when
            given. Left out, the "Molecular Nodes" preset is loaded only into a
            scene with no molecules in it. ``None`` binds to the current scene
            without loading anything.
        look : str | None | Unset, optional
            Color-management look, or ``None`` for no look; left out, it is
            whatever ``view_transform`` leaves it as.
        """
        addon.register()
        assets.install()
        self._compositor: CompositorTree | None = None
        self._world: WorldTree | None = None

        requested = template is not _UNSET
        if isinstance(template, Unset):
            template = _DEFAULT_TEMPLATE

        session = get_session()
        # a molecule deleted from the outliner shouldn't count as something to lose
        session.prune()
        if template and (requested or session.n_items == 0):
            # the preset's settings are applied first, then the arguments below
            self.load_preset(template=template)
        else:
            self._bind()

        self.engine = engine
        self.resolution = resolution
        self.camera = Camera()
        self.transparent = transparent
        if view_transform is not None:
            self.view_transform = view_transform
        # valid looks depend on the view transform, so it is set second
        if not isinstance(look, Unset):
            self.look = look
        if background is not None:
            self.background = background

    def _bind(self) -> None:
        """
        Attach to the scene as it stands, without resetting anything on it.

        Unlike :meth:`_scene_changed`, the scene has not been replaced, so its
        compositor is only built if it doesn't have one - rebuilding would
        discard a compositor that has been set up.
        """
        self._compositor = None
        self._world = None
        get_session().prune()
        if self.scene.compositing_node_group is None:
            setup_compositor(self.scene)

    def _scene_changed(self) -> None:
        """
        Rebind scene-backed state after the scene has been replaced.

        The world and compositor builders hold references to the old scene's
        node trees, so they are discarded and the compositor (with the
        annotation overlay) is prepared on the new scene. Entities whose objects
        did not survive the swap are dropped from the session, which would
        otherwise keep raising ``LinkedObjectError`` when accessed.
        """
        self._compositor = None
        self._world = None
        get_session().prune()
        setup_compositor(self.scene)

    @property
    def scene(self) -> bpy.types.Scene:
        """
        Get the active Blender scene.

        Returns
        -------
        bpy.types.Scene
            The current context scene.
        """
        scene = bpy.context.scene
        assert scene
        return scene

    @property
    def resolution(self) -> tuple[int, int]:
        """
        Get the render resolution.

        Returns
        -------
        tuple[int, int]
            A tuple containing the x and y resolution values.
        """
        x: int = self.scene.render.resolution_x
        y: int = self.scene.render.resolution_y
        return (x, y)

    @resolution.setter
    def resolution(self, value: tuple[int, int]) -> None:
        """
        Set the render resolution.

        Parameters
        ----------
        value : tuple[int, int]
            A tuple containing the x and y resolution values.
        """
        self.scene.render.resolution_x = value[0]
        self.scene.render.resolution_y = value[1]

    @property
    def engine(self) -> Cycles | EEVEE:
        """
        Get the active render engine.

        Returns
        -------
        EEVEE | Cycles
            The active engine configuration object. Kept in sync with the
            scene, so an engine switch made outside of this class (e.g. in the
            Blender UI or by loading a .blend file) is reflected here.
        """
        engine_id = self.scene.render.engine
        if self._engine.name != engine_id:
            # the engine was changed outside of this class - rebind without
            # applying the constructor defaults over the scene's settings
            self._engine = Cycles() if engine_id == "CYCLES" else EEVEE()
        return self._engine

    @engine.setter
    def engine(self, value: Cycles | EEVEE | _RENDER_ENGINES) -> None:
        """
        Set the render engine.

        Parameters
        ----------
        value : EEVEE | Cycles | str
            Either an engine configuration instance or a case-insensitive
            string: ``"EEVEE"`` or ``"CYCLES"``.

        Raises
        ------
        ValueError
            If an unsupported string is provided.
        ValueError
            If the value is neither a valid string nor supported engine type.
        """
        if isinstance(value, Cycles) or isinstance(value, EEVEE):
            self._engine = value
        elif isinstance(value, str):
            if value.upper() == "CYCLES":
                self._engine = Cycles()
            elif value.upper() in [
                "EEVEE",
                "BLENDER_EEVEE_NEXT",
                "BLENDER_EEVEE",
            ]:
                self._engine = EEVEE()
            else:
                raise ValueError("String does not match either 'EEVEE' or 'CYCLES'")
        else:
            raise ValueError(
                "Must be either a string selecting the render engine or a dataclass mn.scene.Cycles()"
            )

        self._engine._enable_engine()
        # settings given to the engine's constructor are applied on activation
        self._engine._apply_settings()

    @property
    def fps(self) -> int:
        """
        Get and set the frame rate expressed in frames per second.

        Returns
        -------
        int
            The current FPS value.
        """
        return self.scene.render.fps

    @fps.setter
    def fps(self, value: int) -> None:
        """
        Get and set the frame rate expressed in frames per second.

        Parameters
        ----------
        value : int
            The FPS value to set.
        """
        self.scene.render.fps = value

    @property
    def frame_start(self) -> int:
        """
        Get the start frame of the animation.

        Returns
        -------
        int
            The start frame number.
        """
        return self.scene.frame_start

    @frame_start.setter
    def frame_start(self, value: int) -> None:
        """
        Set the start frame of the animation.

        Parameters
        ----------
        value : int
            The start frame number to set.
        """
        self.scene.frame_start = value

    @property
    def frame_end(self) -> int:
        """
        Get the end frame of the animation.

        Returns
        -------
        int
            The end frame number.
        """
        return self.scene.frame_end

    @frame_end.setter
    def frame_end(self, value: int) -> None:
        """
        Set the end frame of the animation.

        Parameters
        ----------
        value : int
            The end frame number to set.
        """
        self.scene.frame_end = value

    @property
    def transparent(self) -> bool:
        """
        Get the transparency setting for rendering.

        Returns
        -------
        bool
            True if transparency is enabled, False otherwise.
        """
        return self.scene.render.film_transparent

    @transparent.setter
    def transparent(self, value: bool) -> None:
        """
        Set the transparency setting for rendering.

        Parameters
        ----------
        value : bool
            True to enable transparency, False to disable.
        """
        self.scene.render.film_transparent = value

    @property
    def compositor(self) -> CompositorTree:
        """
        The scene compositor node tree.

        Build post-processing effects with ``nodebpy.compositor`` nodes, either
        by appending (``with canvas.compositor as tree``) or from a clean graph
        (``canvas.compositor.reset()``).

        Returns
        -------
        molecularnodes.scene.compositor.CompositorTree
            Builder bound to the active scene's compositor tree.
        """
        if self._compositor is None:
            self._compositor = CompositorTree(self.scene)
        return self._compositor

    @property
    def world(self) -> WorldTree:
        """
        The scene world shader node tree (lighting & background).

        Returns
        -------
        molecularnodes.scene.world.WorldTree
            Builder bound to the active scene's world shader tree.
        """
        if self._world is None:
            self._world = WorldTree(self.scene)
        return self._world

    @property
    def background(self) -> Tuple[float, float, float, float]:
        """
        Get the world background color.

        Returns
        -------
        tuple[float, float, float, float]
            RGBA values in the range [0, 1].
        """
        return self.world.background

    @background.setter
    def background(self, value: Tuple[float, float, float, float]) -> None:
        """
        Set the world background color.

        Parameters
        ----------
        value : tuple[float, float, float, float]
            RGBA values in the range [0, 1].
        """
        self.world.background = value

    @property
    def samples(self) -> int:
        """
        Get the render sample count from the active engine.

        Returns
        -------
        int
            Number of samples the active render engine is configured for.
        """
        return self.engine.samples

    @samples.setter
    def samples(self, value: int) -> None:
        """
        Set the render sample count on the active engine.

        Parameters
        ----------
        value : int
            Number of samples to render with.
        """
        self.engine.samples = value

    @property
    def frame(self) -> int:
        """
        Get the current scene frame.

        Returns
        -------
        int
            The current frame number.
        """
        return self.scene.frame_current

    @frame.setter
    def frame(self, value: int) -> None:
        """
        Set the current scene frame.

        Parameters
        ----------
        value : int
            The frame number to set. Uses ``frame_set`` so animation data updates.
        """
        self.scene.frame_set(value)

    @property
    def frame_range(self) -> tuple[int, int]:
        """
        Get the scene frame range.

        Returns
        -------
        tuple[int, int]
            The ``(frame_start, frame_end)`` of the scene.
        """
        return (self.scene.frame_start, self.scene.frame_end)

    @frame_range.setter
    def frame_range(self, value: tuple[int, int]) -> None:
        """
        Set the scene frame range.

        Parameters
        ----------
        value : tuple[int, int]
            The ``(frame_start, frame_end)`` to set.
        """
        self.scene.frame_start, self.scene.frame_end = value

    @property
    def render_scale(self) -> int:
        """
        Get the render resolution percentage.

        Returns
        -------
        int
            The resolution percentage applied to the render (100 = full).
        """
        return self.scene.render.resolution_percentage

    @render_scale.setter
    def render_scale(self, value: int) -> None:
        """
        Set the render resolution percentage.

        Parameters
        ----------
        value : int
            Percentage of the resolution to render at (100 = full).
        """
        self.scene.render.resolution_percentage = value

    @property
    def _view_settings(self) -> bpy.types.ColorManagedViewSettings:
        view_settings = self.scene.view_settings
        assert view_settings
        return view_settings

    @property
    def exposure(self) -> float:
        """
        Get the color-management exposure.

        Returns
        -------
        float
            Exposure applied in the view transform.
        """
        return self._view_settings.exposure

    @exposure.setter
    def exposure(self, value: float) -> None:
        """
        Set the color-management exposure.

        Parameters
        ----------
        value : float
            Exposure to apply in the view transform.
        """
        self._view_settings.exposure = value

    @property
    def gamma(self) -> float:
        """
        Get the color-management gamma.

        Returns
        -------
        float
            Gamma applied in the view transform.
        """
        return self._view_settings.gamma

    @gamma.setter
    def gamma(self, value: float) -> None:
        """
        Set the color-management gamma.

        Parameters
        ----------
        value : float
            Gamma to apply in the view transform.
        """
        self._view_settings.gamma = value

    @property
    def pixel_size(self) -> float:
        """
        Size of one rendered pixel in nanometres, for scale bars.

        Exact for an orthographic camera. A perspective camera has no single
        scale, so this is the size at the mid-depth of the entities.

        Returns
        -------
        float
            Nanometres per pixel, including ``render_scale``.
        """
        return _pixel_size(self.scene)

    @property
    def look(self) -> str:
        """
        Get the color-management look (contrast preset).

        Returns
        -------
        str
            The active look, e.g. ``"None"`` or ``"AgX - Medium High Contrast"``.
        """
        return self._view_settings.look

    @look.setter
    def look(self, value: str | None) -> None:
        """
        Set the color-management look (contrast preset).

        Parameters
        ----------
        value : str | None
            The look to apply, or ``None`` for no look. Valid values depend on the
            active view transform, whose prefix can be left out:
            ``"High Contrast"`` is ``"AgX - High Contrast"`` under AgX.
        """
        look = "None" if value is None else value
        try:
            self._view_settings.look = look  # ty: ignore[invalid-assignment]
        except TypeError as error:
            try:
                prefixed = f"{self._view_settings.view_transform} - {look}"
                self._view_settings.look = prefixed  # ty: ignore[invalid-assignment]
            except TypeError:
                # the error for the name as it was given lists the valid ones
                raise error from None

    @property
    def passes(self) -> list[str]:
        """
        Get the enabled render passes.

        Returns
        -------
        list[str]
            Names of the enabled passes from :data:`RENDER_PASSES`.
        """
        view_layer = self.scene.view_layers[0]
        return [
            name for name, attr in RENDER_PASSES.items() if getattr(view_layer, attr)
        ]

    @passes.setter
    def passes(self, value: list[str]) -> None:
        """
        Enable a set of render passes (for use in the compositor).

        Parameters
        ----------
        value : list[str]
            Names of passes to enable from :data:`RENDER_PASSES`; all others are
            disabled.

        Raises
        ------
        ValueError
            If a name is not a recognised pass.
        """
        view_layer = self.scene.view_layers[0]
        requested = set(value)
        unknown = requested - set(RENDER_PASSES)
        if unknown:
            raise ValueError(
                f"Unknown render pass(es): {sorted(unknown)}. "
                f"Valid passes are {sorted(RENDER_PASSES)}."
            )
        for name, attr in RENDER_PASSES.items():
            setattr(view_layer, attr, name in requested)

    @property
    def aovs(self) -> list[str]:
        """
        Names of the AOV (arbitrary output variable) passes on the view layer.

        Returns
        -------
        list[str]
            The AOV names, in view-layer order.
        """
        return [aov.name for aov in self.scene.view_layers[0].aovs]

    def add_aov(
        self, name: str, type: Literal["VALUE", "COLOR"] = "VALUE"
    ) -> bpy.types.AOV:
        """
        Add a named AOV (arbitrary output variable) pass to the view layer.

        An AOV is a custom render pass that materials write to with an
        ``AOV Output`` shader node (see
        :func:`molecularnodes.material.add_aov`). Once added it appears as an
        output socket of that name on the compositor's Render Layers node,
        where ``Value to Mask`` turns a float AOV such as ``chain_id`` into a
        mask. Adding a name that already exists returns the existing pass.

        ```python
        canvas.add_aov("chain_id")
        mn.material.add_aov(mol.styles[0].material, "chain_id")
        ```

        Parameters
        ----------
        name : str
            Name of the pass, matched by the ``AOV Output`` node's name.
        type : {"VALUE", "COLOR"}, default "VALUE"
            Whether the pass carries a float or a colour per pixel.

        Returns
        -------
        bpy.types.AOV
            The view-layer pass.
        """
        return add_view_layer_aov(self.scene.view_layers[0], name, type)

    @property
    def view_transform(self) -> ViewTransform:
        """
        Get the current view transform setting.

        Returns
        -------
        ViewTransform
            The current view transform. As a ``StrEnum`` this also compares equal
            to its Blender string value.
        """
        return ViewTransform(self._view_settings.view_transform)

    @view_transform.setter
    def view_transform(self, value: ViewTransform | str) -> None:
        """
        Set the view transform setting.

        Parameters
        ----------
        value : ViewTransform | str
            The view transform to set. Accepts a ``ViewTransform``, its full name
            (case-insensitive), or its short enum name (e.g. ``"agx"``,
            ``"filmic_log"``). ``"Standard"`` and ``"Khronos"`` also clear the
            look, so that colors come out as specified; set ``look`` afterwards
            to add one.
        """
        view_transform = ViewTransform(value)
        self._view_settings.view_transform = view_transform  # ty: ignore[invalid-assignment]
        # Blender carries the preset's contrast look across view transforms
        if view_transform in (ViewTransform.STANDARD, ViewTransform.KHRONOS):
            self._view_settings.look = "None"  # ty: ignore[invalid-assignment]

    def look_at(
        self,
        target: MolecularEntity | bpy.types.Object | npt.ArrayLike,
        viewpoint: Viewpoint | str | Sequence[float] | None = None,
        margin: float = 0.05,
        occluders: MolecularEntity
        | bpy.types.Object
        | npt.ArrayLike
        | Sequence[MolecularEntity | bpy.types.Object]
        | None = None,
    ) -> None:
        """
        Position the camera to look at and contain a target.

        The camera is moved as close to the target as keeping all of it in frame
        allows, without changing where it points, leaving a small margin so that
        the subject does not sit right against the edge of the frame.

        Parameters
        ----------
        target : MolecularEntity | bpy.types.Object | array_like
            What to look at: a Molecular Nodes entity, a Blender object, or any
            ``(N, 3)`` set of positions - a bounding box from ``get_view()``, or
            the positions themselves. Views can be combined with ``+`` before
            passing.

            An entity or object is framed on the geometry it *renders*, so
            styling one chain of four frames that chain rather than the whole
            molecule.
        viewpoint : Viewpoint | str | Sequence[float], optional
            Viewing direction along a principal axis — one of
            {"default", "front", "back", "top", "bottom", "left", "right"} —
            or a custom XYZ Euler rotation as three angles in degrees.

            Or a direction chosen from the target itself, one of
            [](`molecularnodes.viewpoint.METHODS`) or ``"raycast"``:
            ``"pca"`` looks along the target's thinnest axis, ``"unobstructed"``
            and ``"visible_area"`` find the view in which the least of the
            target is hidden behind ``occluders``, ``"raycast"`` does the same
            against the rendered meshes, and ``"entropy"`` the view showing the
            most of the target's parts at similar sizes. Experimental.
        margin : float, default 0.05
            Fraction of the frame to leave empty around the target. ``0`` fits
            the target exactly to the frame, ``0.1`` leaves a ten percent
            border, and a negative value crops in past its edges.
        occluders : MolecularEntity | bpy.types.Object | array_like | list, optional
            What could hide the target, for ``"unobstructed"``,
            ``"visible_area"`` and ``"raycast"``. Defaults to every visible
            object in the scene other than the camera.

        Examples
        --------
        ```{python}
        import molecularnodes as mn

        canvas = mn.Canvas(engine="CYCLES", resolution=(400, 300))
        canvas.samples = 8
        mol = mn.Molecule.fetch("8H1B").add_style("cartoon", selection="chainID A")

        # frames the styled chain, not the whole molecule
        canvas.look_at(mol, viewpoint="front")
        display(canvas.snapshot())

        # room to breathe, and framing on a selection rather than the whole entity
        canvas.look_at(mol.get_view("chainID A and resid 1-40"), margin=0.15)
        display(canvas.snapshot())
        ```

        See Also
        --------
        molecularnodes.scene.camera.Camera.frame_points : The underlying solve.
        """
        if isinstance(target, MolecularEntity):
            target = target.object
        if isinstance(target, bpy.types.Object):
            points = blender_utils.evaluated_points(target)
        else:
            points = target
        # set the camera viewpoint if specified
        if isinstance(viewpoint, str) and viewpoint in (*_viewpoint.METHODS, "raycast"):
            self.camera.set_basis(self._choose_view(points, viewpoint, occluders))
        elif viewpoint is not None:
            self.camera.set_viewpoint(viewpoint)
        self.camera.frame_points(points, margin=margin, scene=self.scene)

    def _occluder_objects(self, occluders) -> list[bpy.types.Object]:
        if occluders is None:
            return [
                obj
                for obj in self.scene.objects
                if obj.type in {"MESH", "POINTCLOUD", "CURVES"}
                and obj.visible_get()
                and not obj.hide_render
            ]
        if isinstance(occluders, (MolecularEntity, bpy.types.Object)):
            occluders = [occluders]
        return [o.object if isinstance(o, MolecularEntity) else o for o in occluders]

    def _choose_view(self, points, method: str, occluders):
        """The camera basis the given viewpoint method picks for ``points``."""
        points = framing.as_points(points)
        if method == "raycast":
            trees = [
                _WorldBVH(obj, bpy.context.evaluated_depsgraph_get())
                for obj in self._occluder_objects(occluders)
                if obj.type == "MESH"
            ]
            scorer = _viewpoint.ray_scorer(trees, points)
            return _viewpoint.look_along(_viewpoint.search(scorer, resolution=128))
        if method in ("unobstructed", "visible_area"):
            if occluders is not None and not isinstance(
                occluders, (MolecularEntity, bpy.types.Object, list, tuple)
            ):
                blockers = framing.as_points(occluders)
            else:
                objects = self._occluder_objects(occluders)
                chunks = [blender_utils.evaluated_points(obj) for obj in objects]
                chunks = [c for c in chunks if len(c)]
                blockers = np.concatenate(chunks) if chunks else None
            if blockers is not None:
                # rendered geometry is far denser than the spheres standing in for it
                blockers = _viewpoint.thin(blockers, _viewpoint.DEFAULT_RADIUS)
                blockers = _viewpoint.without_near(blockers, points, 0.2)
            return _viewpoint.best_view(points, method, occluders=blockers)
        return _viewpoint.best_view(points, method)

    def clear(self) -> None:
        """
        Empty the scene, keeping the setup that renders it.

        Removes the molecules and any other content objects, and purges the data
        they leave behind. The camera and lights are kept, as are the render
        settings, world shader and compositor - all of which are how the scene
        is lit and rendered rather than what is in it. The canvas is left
        configured and ready to render whatever is added next.

        Notes
        -----
        Data-blocks orphaned by the removed objects are purged recursively. A
        single molecule leaves over a hundred behind - its mesh, material and
        the node groups backing its styles - which would otherwise accumulate in
        the file on every load-and-clear cycle. This also collects unused
        data-blocks that were already in the file.

        Objects that are not cameras or lights are removed, so set dressing such
        as the preset's backdrop does not survive. Use
        [](`~mn.Canvas.load_preset`) to bring a whole preset scene back.

        Only this canvas's scene is emptied - objects living in other scenes of
        the same file are left alone.

        Examples
        --------
        Clearing between renders keeps the lighting and the render settings:

        ```{python}
        import molecularnodes as mn

        canvas = mn.Canvas(engine="CYCLES", resolution=(400, 300))
        canvas.samples = 8

        for code in ["4ozs", "8H1B"]:
            mol = mn.Molecule.fetch(code).add_style("cartoon")
            canvas.look_at(mol)
            display(canvas.snapshot())
            canvas.clear()

        print(canvas.resolution, canvas.samples, type(canvas.engine).__name__)
        ```
        """
        session = get_session()
        # drop entities whose object has already gone before touching any of
        # them, so that one stale entry can't abort the whole clear
        session.prune()

        # entities are removed through the session so that their annotation
        # objects are cleaned up along with them, but only the ones that are
        # actually in this canvas's scene
        for entity in list(session.entities.values()):
            if entity.name in self.scene.objects:
                session.remove(entity.uuid)

        # a timeline's camera rig goes too, leaving the camera where it was
        self.camera.unrig()
        for obj in list(self.scene.objects):
            if obj.type in {"CAMERA", "LIGHT"}:
                continue
            bpy.data.objects.remove(obj, do_unlink=True)

        # the node groups behind a style hang off the object's modifier tree, so
        # only a recursive purge collects them once the object itself is gone
        bpy.ops.outliner.orphans_purge(
            do_local_ids=True, do_linked_ids=False, do_recursive=True
        )

    def load_preset(
        self,
        template: Path | str | None = "Molecular Nodes",
        engine: Cycles | EEVEE | _RENDER_ENGINES | None = None,
    ) -> None:
        """
        Load a preset scene, replacing everything in the current one.

        A preset is a whole scene - its lighting setup, camera, world shader and
        render settings - so loading one replaces all of them. The shipped
        "Molecular Nodes" preset is a small studio: a backdrop, a camera, a key
        light and a rim light.

        To empty the scene while keeping how it is rendered, use
        [](`~mn.Canvas.clear`) instead.

        Parameters
        ----------
        template : pathlib.Path | str | None, default "Molecular Nodes"
            Name of an installed Blender app template, a path to a ``.blend``
            file, or ``None`` to use Blender's default startup file.
        engine : EEVEE | Cycles | str, optional
            Render engine to configure after loading. When not given, the
            engine defined by the preset is used.

        Raises
        ------
        ValueError
            If ``template`` is not ``None``, not a valid ``.blend`` file path,
            and not a known app template name.

        Examples
        --------
        ```{python}
        import bpy
        import molecularnodes as mn

        canvas = mn.Canvas()
        canvas.load_preset()
        print(sorted(obj.name for obj in bpy.data.objects))
        ```
        """
        if template is None:
            bpy.ops.wm.read_homefile(app_template="")
            self._scene_changed()
        else:
            file = Path(template) if isinstance(template, str) else template
            if file.is_file() and file.suffix == ".blend":
                self.load(file)
            elif isinstance(template, str):
                startup = find_startup(template)
                if startup is None:
                    raise ValueError(
                        f"Template '{template}' is not a valid .blend file or app template name."
                    )
                # given the file explicitly, Blender raises if it has gone missing
                # since; by name alone it warns and loads the factory startup instead
                bpy.ops.wm.read_homefile(filepath=str(startup), app_template=template)
                self._scene_changed()

            else:
                raise ValueError(
                    f"Template '{template}' is not a valid .blend file or app template name."
                )

        if engine is not None:
            self.engine = engine

    def load(self, path: str | Path) -> None:
        """
        Load a .blend file replacing the current scene.

        Parameters
        ----------
        path : str | Path
            The file path to the .blend file to load.
        """
        file_path = Path(path) if isinstance(path, str) else path
        if not file_path.is_file() or file_path.suffix != ".blend":
            raise ValueError(f"File '{path}' is not a valid .blend file.")
        bpy.ops.wm.open_mainfile(filepath=str(file_path.resolve()))
        self._scene_changed()

    def _render_still(
        self,
        path_stem: Path,
        file_format: _IMAGE_FORMATS = "PNG",
        render_scale: int = 100,
    ) -> Path:
        """
        Render the scene as it stands to ``path_stem`` plus the format's file
        extension, restoring the render settings afterwards.

        Parameters
        ----------
        path_stem : pathlib.Path
            Destination path without an extension; the extension Blender uses
            for ``file_format`` is appended.
        file_format : str, default "PNG"
            File format of the rendered image, one of Blender's still-image
            formats (see :data:`_IMAGE_FORMATS`).
        render_scale : int, default 100
            Scale of the rendered image with respect to the resolution.

        Returns
        -------
        pathlib.Path
            Path of the written image file.
        """
        render_settings = self.scene.render
        image_settings = render_settings.image_settings
        with ExitStack() as stack:
            temp_override_properties(
                stack,
                [
                    (image_settings, "media_type", "IMAGE"),
                    (image_settings, "file_format", file_format),
                    (render_settings, "resolution_percentage", render_scale),
                    *_sample_cap_overrides(self.scene),
                ],
            )
            render_file = path_stem.with_name(
                path_stem.name + render_settings.file_extension
            )
            temp_override_properties(
                stack, [(render_settings, "filepath", str(render_file))]
            )
            # suppress stdout output generated by render process
            with suppress_stdout():
                bpy.ops.render.render(write_still=True, animation=False)
        return render_file

    def record(
        self,
        path: str | Path | None = None,
        fps: float | None = None,
        render_scale: int = 100,
        frames_dir: str | Path | None = None,
        overwrite: bool = True,
    ) -> FrameRecorder:
        """
        Start a frame-by-frame recording of the scene.

        Where [](`~mn.Canvas.animation`) plays back the Blender timeline, a
        recording puts the loop in your hands: change anything about the scene
        between frames and call ``render()`` on the recorder to capture the
        scene as it stands as the next frame, then ``finalize()`` to assemble
        the frames into an MP4 or GIF.

        Parameters
        ----------
        path : str | Path | None, optional
            Default file path for ``finalize()`` to write the animation to.
            When the recorder is used as a context manager, leaving the
            ``with`` block without an exception finalizes to this path
            automatically.
        fps : float, optional
            Default frame rate for ``finalize()``. When not specified, the
            scene's fps is used.
        render_scale : int, default 100
            Scale the frames are rendered at with respect to the resolution.
        frames_dir : str | Path | None, optional
            Directory to render the PNG frames into, created if it doesn't
            exist. Frames written there are kept after the recorder is gone.
            When not given, frames go to a temporary directory that is
            removed with the recorder.
        overwrite : bool, default True
            When ``False``, a frame whose numbered file already exists in
            ``frames_dir`` is reused instead of re-rendered, so re-running
            the same loop resumes an interrupted recording, only rendering
            the frames that are missing. Requires ``frames_dir``.

        Returns
        -------
        molecularnodes.scene.recorder.FrameRecorder
            The recorder holding the captured frames.

        Examples
        --------
        ```{python}
        import molecularnodes as mn

        canvas = mn.Canvas(engine="CYCLES", resolution=(400, 300))
        canvas.samples = 8
        mol = mn.Molecule.fetch("4ozs").add_style("cartoon")

        movie = canvas.record(fps=12)
        for angle in range(0, 360, 45):
            canvas.look_at(mol, viewpoint=(90, 0, angle))
            movie.render()
        movie.finalize()
        ```

        See Also
        --------
        molecularnodes.scene.recorder.FrameRecorder : The recorder itself.
        molecularnodes.Canvas.animation : Render an animation from the timeline.
        """
        return FrameRecorder(
            self,
            path=path,
            fps=fps,
            render_scale=render_scale,
            frames_dir=frames_dir,
            overwrite=overwrite,
        )

    def timeline(
        self,
        fps: int | None = None,
        start: int | None = None,
        *,
        log_distance: bool = True,
    ) -> Timeline:
        """
        Start a storyboard that compiles to keyframes on the scene.

        Clips - camera moves from ``canvas.camera``, value tweens, trajectory
        playback - are played in order with an easing and a run time, and the
        timeline writes them as Blender keyframes. Nothing runs at render time:
        the scene is left animated, so [](`~mn.Canvas.animation`) renders it
        and it can be scrubbed and edited in Blender.

        Parameters
        ----------
        fps : float, optional
            Frame rate to set on the scene before timing anything.
        start : int, optional
            Scene frame the storyboard begins on; the scene's start frame when
            left out.
        log_distance : bool, default True
            Whether camera moves that change the camera's distance from its
            pivot ease it in log space, so a dive zooms by the same percentage
            on every frame. A clip's own ``log=`` overrides it; in Blender it is
            the camera's ``mn_log`` property, keyed constant per segment.

        Returns
        -------
        molecularnodes.scene.timeline.Timeline
            Use as a context manager: leaving the block fits the scene's frame
            range to what was played.

        Examples
        --------
        ```{python}
        import molecularnodes as mn

        canvas = mn.Canvas(engine="CYCLES", resolution=(400, 300))
        canvas.samples = 8
        mol = mn.Molecule.fetch("4ozs").add_style("cartoon")
        cartoon = mol.styles["Style Cartoon"]
        canvas.look_at(mol, viewpoint="front")

        with canvas.timeline(fps=24) as t:
            t.play([canvas.camera.orbit(90), t.tween(cartoon.i.loop_radius, 1.0)], 2)
            t.wait(0.5)
            t.play(canvas.camera.focus(mol.get_view("resid 1-20"), fstop=0.05))
        print(t)
        display(canvas.snapshot(frame=t.frame_end))
        ```
        """
        return Timeline(self, fps=fps, start=start, log_distance=log_distance)

    def snapshot(
        self,
        path: str | Path | None = None,
        frame: int | None = None,
        file_format: _IMAGE_FORMATS = "PNG",
        render_scale: int = 100,
    ) -> "Image | None":
        """
        Render an image of the current scene.

        Parameters
        ----------
        path : str | Path | None, optional
            File path to write the rendered image to. The image is returned
            for display regardless of whether a path is given.

        frame : int, optional
            Frame number of scene to render. When not specified,
            current scene's current_frame is used

        file_format : str, optional
            File format of the rendered image, one of Blender's still-image
            formats, e.g. ``"PNG"``, ``"JPEG"``, ``"TIFF"``, ``"OPEN_EXR"``.

        render_scale : int, optional
            Scale of the rendered image with respect to the resolution.

        Returns
        -------
        IPython.display.Image | None
            The rendered image, which displays automatically as the result of
            a notebook cell. ``None`` if IPython is not installed or the
            format cannot be displayed in a notebook (e.g. ``"OPEN_EXR"``).
        """
        scene = self.scene
        with ExitStack() as stack:
            # restore the current frame (and animation state) afterwards
            stack.enter_context(_restore_frame(scene))
            if frame is not None:
                # only frame_set will update animation data,
                # scene.frame_current will only update the timeline
                scene.frame_set(frame)
            tmp_dir = stack.enter_context(tempfile.TemporaryDirectory())
            render_file = self._render_still(
                Path(tmp_dir) / "snapshot",
                file_format=file_format,
                render_scale=render_scale,
            )
            data = render_file.read_bytes()
            if path:
                shutil.copy(render_file, path)
        ipython_format = _IPYTHON_IMAGE_FORMATS.get(file_format.upper())
        if Image is None or ipython_format is None:
            return None
        return Image(data=data, format=ipython_format)

    def animation(
        self,
        path: str | Path | None = None,
        frame_start: int | None = None,
        frame_end: int | None = None,
        render_scale: int = 100,
        fps: float | None = None,
        format: _ANIMATION_FORMATS | None = None,
    ) -> "Video | Image | None":
        """
        Render an animation of the current scene.

        Parameters
        ----------
        path : str | Path | None, optional
            File path to write the rendered animation to. The animation is
            returned for display regardless of whether a path is given.

        frame_start : int, optional
            Start frame of the animation. When not specified, current scene's
            start frame is used

        frame_end : int, optional
            End frame of the animation. When not specified, current scene's
            end frame is used

        render_scale : int, optional
            Scale of the rendered animation frames with respect to the resolution.

        fps : float, optional
            Frame rate of the animation. When not specified, the scene's
            fps is used.

        format : str, optional
            Output format, either ``"MP4"`` or ``"GIF"`` (case-insensitive).
            When not specified, inferred from the suffix of ``path``,
            defaulting to MP4. GIF output requires the ``pillow`` package.

        Returns
        -------
        IPython.display.Video | IPython.display.Image | None
            The rendered animation (a ``Video`` for MP4, an ``Image`` for
            GIF), which displays automatically as the result of a notebook
            cell. ``None`` if IPython is not installed.
        """
        # determine frame range
        start = self.frame_start if frame_start is None else frame_start
        end = self.frame_end if frame_end is None else frame_end
        if end < start:
            raise ValueError(f"End frame {end} cannot be less than start frame {start}")

        format = _resolve_format(path, format)

        scene = self.scene
        render_settings = scene.render
        image_settings = render_settings.image_settings
        # temporary properties to override
        # (owner, property name, temporary value)
        override_props: list[tuple[Any, str, Any]] = [
            (render_settings, "use_lock_interface", True),
            (render_settings, "use_file_extension", True),
            (render_settings, "resolution_percentage", render_scale),
            (scene, "frame_start", start),
            (scene, "frame_end", end),
            *_sample_cap_overrides(scene),
        ]
        if fps is not None:
            override_props.append((render_settings, "fps", fps))
        if format == "MP4":
            override_props += [
                (image_settings, "media_type", "VIDEO"),
                (image_settings, "file_format", "FFMPEG"),
                (render_settings.ffmpeg, "format", "MPEG4"),
                (render_settings.ffmpeg, "codec", "H264"),
            ]
        else:
            # GIF frames are rendered as PNGs and assembled with pillow
            override_props += [
                (image_settings, "media_type", "IMAGE"),
                (image_settings, "file_format", "PNG"),
            ]

        with tempfile.TemporaryDirectory() as tmp_dir, ExitStack() as stack:
            temp_override_properties(stack, override_props)
            # restore the current frame (and animation state) afterwards
            stack.enter_context(_restore_frame(scene))
            # Blender appends the frame range (MP4) or frame number (PNG) and
            # the extension to the output path
            temp_override_properties(
                stack, [(render_settings, "filepath", os.path.join(tmp_dir, ""))]
            )
            with _render_progress(end - start + 1, "Rendering frames"):
                with suppress_stdout():
                    bpy.ops.render.render(animation=True)

            if format == "MP4":
                output_file = next(Path(tmp_dir).glob("*.mp4"))
            else:
                # frame numbers make up the filenames, so sort numerically
                frames = sorted(Path(tmp_dir).glob("*.png"), key=lambda p: int(p.stem))
                output_file = Path(tmp_dir) / "animation.gif"
                _write_gif(frames, output_file, fps if fps is not None else self.fps)

            data = output_file.read_bytes()
            if path:
                shutil.copy(output_file, path)

        if format == "MP4":
            if Video is None:
                return None
            return Video(data=data, embed=True, mimetype="video/mp4")
        if Image is None:
            return None
        return Image(data=data, format="gif")


class _WorldBVH:
    """A BVH of an object's evaluated mesh that takes rays in world space."""

    def __init__(self, obj: bpy.types.Object, depsgraph) -> None:
        self.tree = BVHTree.FromObject(obj, depsgraph)
        self.to_local = obj.matrix_world.inverted()
        self.rotate = self.to_local.to_3x3()

    def ray_cast(self, origin, direction):
        return self.tree.ray_cast(
            self.to_local @ Vector(origin), self.rotate @ Vector(direction)
        )
