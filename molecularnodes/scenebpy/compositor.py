import math
from collections.abc import Generator, Iterable
from contextlib import contextmanager
from typing import Literal, NamedTuple, cast
import bpy
import numpy as np
from bpy.types import CompositorNodeTree
from nodebpy import compositor as c
from nodebpy.builder import ColorSocket, TreeBuilder
from .geometry import evaluated_points


def add_view_layer_aov(
    view_layer: bpy.types.ViewLayer, name: str, type: Literal["VALUE", "COLOR"]
) -> bpy.types.AOV:
    """Add a named AOV pass to the view layer, returning the existing one if
    the name is already taken."""
    aov = view_layer.aovs.get(name)
    if aov is None:
        aov = view_layer.aovs.add()
        aov.name = name
    aov.type = type
    return aov


def _links(socket: bpy.types.NodeSocket) -> bpy.types.NodeLinks:
    """The links of a socket, which the bpy stubs type as optional."""
    links = socket.links
    assert links is not None
    return links


def corner_depths(
    scene: bpy.types.Scene, objects: Iterable[bpy.types.Object]
) -> list[float]:
    """Camera depths, in world units, of the bounding-box corners of the
    objects (evaluated, so modifiers count)."""
    from mathutils import Vector

    camera = scene.camera
    if camera is None:
        return []
    depsgraph = bpy.context.evaluated_depsgraph_get()
    origin = camera.matrix_world.translation
    forward = camera.matrix_world.to_3x3() @ Vector((0.0, 0.0, -1.0))
    forward.normalize()
    depths = []
    for obj in objects:
        evaluated = obj.evaluated_get(depsgraph)
        corners = [evaluated.matrix_world @ Vector(c) for c in evaluated.bound_box]
        if len({corner.to_tuple() for corner in corners}) > 1:
            depths.extend((corner - origin).dot(forward) for corner in corners)
        else:
            # the bounding box misses point clouds made by a modifier
            points = evaluated_points(obj)
            depths.extend(((points - np.array(origin)) @ np.array(forward)).tolist())
    return depths


def depth_range(
    scene: bpy.types.Scene, objects: Iterable[bpy.types.Object]
) -> tuple[float, float]:
    """(near, far) camera depth of the objects, falling back to the camera
    clipping range."""
    depths = corner_depths(scene, objects)
    if depths and max(depths) > min(depths):
        return max(min(depths), 0.0), max(depths)
    camera = scene.camera
    if camera is None:
        return 0.0, 100.0
    data = cast(bpy.types.Camera, camera.data)
    return data.clip_start, data.clip_end


def pixel_size(scene: bpy.types.Scene, objects: Iterable[bpy.types.Object]) -> float:
    """Width of one rendered pixel in world units at the objects: from the
    orthographic scale, or the field of view at the mid-depth of the objects for
    a perspective camera."""
    camera = scene.camera
    render = scene.render
    pixels = max(render.resolution_x, render.resolution_y)
    pixels *= render.resolution_percentage / 100.0
    if camera is None or pixels <= 0:
        return 0.1
    data = cast(bpy.types.Camera, camera.data)
    if data.type == "ORTHO":
        width = data.ortho_scale
    else:
        near, far = depth_range(scene, objects)
        width = 2.0 * (near + far) / 2.0 * math.tan(data.angle / 2.0)
    return width / pixels


class ResetCompositorSockets(NamedTuple):
    """The sockets to build between, as returned by `CompositorTree.reset()`."""

    image: ColorSocket
    output: ColorSocket


class CompositorTree(TreeBuilder[CompositorNodeTree]):
    """Builder for the scene's compositor node tree.

    Use it as a context manager to append nodes, or :meth:`reset` to start from a clean
    ``Render Layers -> output`` graph and build the post-processing chain
    yourself with ``nodebpy.compositor`` nodes.

    ```python
    from nodebpy import compositor as c

    with canvas.compositor.reset() as (image, output):
        image >> c.Glare.bloom() >> output
    ```

    Execution settings for the render-time compositor are exposed as
    properties: :attr:`device`, :attr:`precision`, :attr:`denoise_device`,
    :attr:`denoise_preview_quality` and :attr:`denoise_final_quality`.

    ```python
    # on a headless machine without a GPU
    canvas.compositor.device = "CPU"
    ```

    Notes
    -----
    The surface is intentionally minimal — raw ``nodebpy`` node construction. We
    may later add higher-level convenience wrappers (e.g. ``add_glare()``,
    ``add_vignette()``) that build common effects in one call, but for now
    effects are composed by the user directly.
    """

    def __init__(self, scene: bpy.types.Scene) -> None:
        self._scene = scene
        if scene.compositing_node_group is None:
            scene.compositing_node_group = bpy.data.node_groups.new(
                "Compositor Nodes", "CompositorNodeTree"
            )
        assert scene.compositing_node_group is not None
        super().__init__(scene.compositing_node_group)

    def _wrap(self, socket: bpy.types.NodeSocket) -> ColorSocket:
        """Wrap an existing Blender socket as a socket bound to this tree."""
        wrapped = ColorSocket(socket)
        wrapped._tree = self
        return wrapped

    def _render_layers_node(self) -> bpy.types.Node:
        """The Render Layers node feeding the tree, adding it if it is missing."""
        for node in self.tree.nodes:
            if node.bl_idname == "CompositorNodeRLayers":
                return node
        return self.tree.nodes.new("CompositorNodeRLayers")

    @property
    def device(self) -> str:
        """Device the compositor executes on: ``"CPU"`` or ``"GPU"``.

        Blender defaults to ``"GPU"``. Set to ``"CPU"`` on headless machines
        without a GPU, where GPU compositing aborts the render.
        """
        return self._scene.render.compositor_device

    @device.setter
    def device(self, value: str) -> None:
        self._scene.render.compositor_device = value.upper()  # ty: ignore[invalid-assignment]

    @property
    def precision(self) -> str:
        """Precision the compositor executes at: ``"AUTO"`` or ``"FULL"``.

        ``"AUTO"`` uses reduced precision for final renders; ``"FULL"`` always
        uses full precision.
        """
        return self._scene.render.compositor_precision

    @precision.setter
    def precision(self, value: str) -> None:
        self._scene.render.compositor_precision = value.upper()  # ty: ignore[invalid-assignment]

    @property
    def denoise_device(self) -> str:
        """Device Denoise nodes execute on: ``"AUTO"``, ``"CPU"`` or ``"GPU"``."""
        return self._scene.render.compositor_denoise_device

    @denoise_device.setter
    def denoise_device(self, value: str) -> None:
        self._scene.render.compositor_denoise_device = value.upper()  # ty: ignore[invalid-assignment]

    @property
    def denoise_preview_quality(self) -> str:
        """Denoise node quality in preview renders: ``"HIGH"``, ``"BALANCED"``
        or ``"FAST"``."""
        return self._scene.render.compositor_denoise_preview_quality

    @denoise_preview_quality.setter
    def denoise_preview_quality(self, value: str) -> None:
        self._scene.render.compositor_denoise_preview_quality = value.upper()  # ty: ignore[invalid-assignment]

    @property
    def denoise_final_quality(self) -> str:
        """Denoise node quality in final renders: ``"HIGH"``, ``"BALANCED"``
        or ``"FAST"``."""
        return self._scene.render.compositor_denoise_final_quality

    @denoise_final_quality.setter
    def denoise_final_quality(self, value: str) -> None:
        self._scene.render.compositor_denoise_final_quality = value.upper()  # ty: ignore[invalid-assignment]

    @property
    def image(self) -> ColorSocket:
        """The rendered image to build the compositor chain from.

        ```python
        with canvas.compositor as tree:
            tree.image >> c.Glare() >> tree.output
        ```
        """
        return self._wrap(self._render_layers_node().outputs["Image"])

    @property
    def output(self) -> ColorSocket:
        """The final image output of the tree, adding it if it is missing.

        ```python
        with canvas.compositor as tree:
            tree.clear() # remove all nodes and interface items
            tree.image >> c.Glare() >> tree.output
        ```
        """
        interface = self.tree.interface
        assert interface is not None
        for item in interface.items_tree:
            if (
                isinstance(item, bpy.types.NodeTreeInterfaceSocket)
                and item.in_out == "OUTPUT"
                and item.socket_type == "NodeSocketColor"
            ):
                return self._wrap(self._output_node().inputs[item.identifier])
        return self.outputs.color("Image")

    @contextmanager
    def reset(self) -> Generator[ResetCompositorSockets]:
        """Clear the tree back to a default state and build within it.

        Discards the existing tree. Use ``with canvas.compositor`` instead to
        append to it.

        ```python
        with canvas.compositor.reset() as (image, output):
            image >> c.Glare.bloom(strength=2.0) >> output
        ```
        """
        with self:
            self.clear()
            render = c.RenderLayers()
            output = self.outputs.color("Image")
            # default passthrough so an empty reset still renders the raw image
            render.o.image >> output
            yield ResetCompositorSockets(render.o.image, output)

    def clear(self) -> None:
        self.tree.nodes.clear()
        if self.tree.interface:
            self.tree.interface.clear()

    def _insert_after_render(self, node) -> None:
        """Re-route every consumer of the rendered image to read from ``node``
        instead, or feed the output when nothing consumed it. Call inside ``with self``."""
        rl_node = self._render_layers_node()
        consumers = [
            to_socket
            for link in _links(rl_node.outputs["Image"])
            if link.to_node != node.node and (to_socket := link.to_socket) is not None
        ]
        if consumers:
            for to_socket in consumers:
                self.tree.links.new(node.node.outputs[0], to_socket)
        else:
            node >> self.output
