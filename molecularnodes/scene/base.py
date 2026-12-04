from pathlib import Path
from typing import Sequence, Tuple
import bpy
import numpy.typing as npt
from .. import assets
from ..scenebpy import base
from ..scenebpy.base import (
    _RENDER_ENGINES,
    RENDER_PASSES,
    Image,
    Video,
    ViewTransform,
    _WorldBVH,
)
from ..scenebpy.camera import Viewpoint
from ..scenebpy.engines import EEVEE, Cycles
from ..scenebpy.geometry import HasObject
from ..scenebpy.utils import _UNSET, Unset
from ..session import get_session
from ..ui import addon
from .compositor import CompositorTree, _entity_objects, setup_compositor
from .world import WorldTree

__all__ = [
    "RENDER_PASSES",
    "Canvas",
    "Image",
    "Video",
    "ViewTransform",
    "_WorldBVH",
]

# the template loaded when nothing else is asked for and there is nothing to lose
_DEFAULT_TEMPLATE = "Molecular Nodes"


class Canvas(base.Canvas):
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
        """
        addon.register()
        assets.install()
        super().__init__(
            engine=engine,
            resolution=resolution,
            transparent=transparent,
            view_transform=view_transform,
            background=background,
            template=template,
        )

    def _default_template(self) -> str | None:
        session = get_session()
        # a molecule deleted from the outliner shouldn't count as something to lose
        session.prune()
        return _DEFAULT_TEMPLATE if session.n_items == 0 else None

    def _content_objects(self) -> list[bpy.types.Object]:
        return _entity_objects()

    def _setup_compositor(self) -> None:
        setup_compositor(self.scene)

    def _bind(self) -> None:
        get_session().prune()
        super()._bind()

    def _scene_changed(self) -> None:
        # entities whose objects did not survive the swap would otherwise keep
        # raising `LinkedObjectError` when accessed
        get_session().prune()
        super()._scene_changed()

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
        if not isinstance(self._compositor, CompositorTree):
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
        if not isinstance(self._world, WorldTree):
            self._world = WorldTree(self.scene)
        return self._world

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
        return super().pixel_size

    def look_at(
        self,
        target: HasObject | bpy.types.Object | npt.ArrayLike,
        viewpoint: Viewpoint | str | Sequence[float] | None = None,
        margin: float = 0.05,
        occluders: HasObject
        | bpy.types.Object
        | npt.ArrayLike
        | Sequence[HasObject | bpy.types.Object]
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
        super().look_at(target, viewpoint, margin=margin, occluders=occluders)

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

        super().clear()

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
        super().load_preset(template, engine)
