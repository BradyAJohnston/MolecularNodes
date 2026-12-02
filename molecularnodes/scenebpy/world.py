from collections.abc import Generator
from contextlib import contextmanager
from typing import Tuple, cast
import bpy
from bpy.types import ShaderNodeTree
from nodebpy import shader as s
from nodebpy.builder import ShaderSocket, TreeBuilder


class WorldTree(TreeBuilder[ShaderNodeTree]):
    """Builder for the scene world's shader node tree (lighting & background).

    Use :attr:`background` for the colour of the Background node, or
    :meth:`reset` to build a world shader from scratch with ``nodebpy.shader``
    nodes.

    ```python
    from nodebpy import shader as s

    canvas.world.background = (0.0, 0.5, 0.5, 1.0)
    with canvas.world.reset() as surface:
        s.Background(color=(0.05, 0.05, 0.05, 1.0), strength=1.0) >> surface
    ```
    """

    def __init__(self, scene: bpy.types.Scene) -> None:
        self._scene = scene
        world = scene.world
        if world is None:
            world = bpy.data.worlds.new("World")
            scene.world = world
        if world.node_tree is None:
            world.use_nodes = True
        assert world.node_tree is not None
        super().__init__(world.node_tree)

    @property
    def _background_socket(self) -> bpy.types.NodeSocketColor:
        for node in self.tree.nodes:
            if node.bl_idname == "ShaderNodeBackground":
                return cast(bpy.types.NodeSocketColor, node.inputs["Color"])
        raise ValueError("The world has no Background node.")

    @property
    def background(self) -> Tuple[float, float, float, float]:
        """World background color as RGBA in the range [0, 1]."""
        r, g, b, a = self._background_socket.default_value
        return (r, g, b, a)

    @background.setter
    def background(self, value: Tuple[float, float, float, float]) -> None:
        self._background_socket.default_value = value

    @contextmanager
    def reset(self) -> Generator[ShaderSocket]:
        """Clear the world shader and build within it.

        Discards the existing shader, and any node the shortcut properties set.
        Yields the ``Surface`` input of the world output to build towards.

        >>> with canvas.world.reset() as surface:
        ...     s.Background(strength=1.0) >> surface
        """
        with self:
            self.clear()
            world_output = s.WorldOutput(is_active_output=True)
            yield world_output.i.surface

    def clear(self) -> None:
        self.tree.nodes.clear()
