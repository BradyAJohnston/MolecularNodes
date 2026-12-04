from typing import cast
import bpy
from ..scenebpy import world

mn_world_shader_node_name = "MN_world_shader"


class WorldTree(world.WorldTree):
    """Builder for the scene world's shader node tree (lighting & background).

    Replaces reaching directly into the ``MN_world_shader`` node. Use the
    convenience properties for the common controls, or :meth:`reset` to build a
    world shader from scratch with ``nodebpy.shader`` nodes. Resetting discards
    ``MN_world_shader``, so the `background`/`hdri_strength` shortcuts stop working
    until it is rebuilt.

    ```python
    from nodebpy import shader as s

    canvas.world.hdri_strength = 1.5
    canvas.world.background = (0.0, 0.5, 0.5, 1.0)
    with canvas.world.reset() as surface:
        s.Background(color=(0.05, 0.05, 0.05, 1.0), strength=1.0) >> surface
    ```
    """

    @property
    def _shader(self) -> bpy.types.Node:
        """The ``MN_world_shader`` node backing the convenience properties."""
        node = self.tree.nodes.get(mn_world_shader_node_name)
        if node is None:
            raise ValueError(
                f"'{mn_world_shader_node_name}' node not found — it is removed by "
                "`reset()`. Rebuild the world shader or reload the template to use "
                "the `background`/`hdri_strength` shortcuts."
            )
        return node

    @property
    def _background_socket(self) -> bpy.types.NodeSocketColor:
        return cast(bpy.types.NodeSocketColor, self._shader.inputs[3])

    @property
    def _strength_socket(self) -> bpy.types.NodeSocketFloat:
        return cast(bpy.types.NodeSocketFloat, self._shader.inputs[1])

    @property
    def hdri_strength(self) -> float:
        """Strength multiplier for the world lighting."""
        return self._strength_socket.default_value

    @hdri_strength.setter
    def hdri_strength(self, value: float) -> None:
        self._strength_socket.default_value = value
