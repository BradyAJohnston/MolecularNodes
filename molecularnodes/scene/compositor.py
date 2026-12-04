from typing import Any, Literal, cast
import bpy
from nodebpy import compositor as c
from ..nodes.compositor import ConeShadow, Illustrate
from ..scenebpy import compositor
from ..scenebpy.compositor import _links, add_view_layer_aov
from ..session import get_session

annotations_image = "mn_annotations"


def _entity_objects() -> list[bpy.types.Object]:
    """The objects of the session's entities, skipping any that have gone."""
    objects = []
    for entity in get_session().entities.values():
        try:
            obj = entity.object
        except Exception:
            continue
        if obj is not None:
            objects.append(obj)
    return objects


def _depth_range(scene: bpy.types.Scene) -> tuple[float, float]:
    """(near, far) camera depth of the entities in the scene, falling back to
    the camera clipping range."""
    return compositor.depth_range(scene, _entity_objects())


def _pixel_size(scene: bpy.types.Scene) -> float:
    """Width of one rendered pixel in nanometres at the entities in the scene."""
    return compositor.pixel_size(scene, _entity_objects())


# shading source for `CompositorTree.illustrate()` -> (view layer pass
# attribute, Render Layers output accessor); "cone" is computed from the depth
# pass by a Cone Shadow node instead
_SHADING_SOURCES = {
    "cone": ("use_pass_z", "depth"),
    "ao": ("use_pass_ambient_occlusion", "ambient_occlusion"),
    "shadow": ("use_pass_shadow", "shadow"),
}


def update_cone_shadows(scene: bpy.types.Scene) -> None:
    """Set the ``Pixel Size`` of every ``Cone Shadow`` node from the current
    camera and resolution, which can change after the node was added. Called
    before each render, so an unlinked ``Pixel Size`` is overwritten."""
    tree = scene.compositing_node_group
    if tree is None:
        return
    for node in tree.nodes:
        if (
            isinstance(node, bpy.types.CompositorNodeGroup)
            and node.node_tree is not None
            and node.node_tree.name == ConeShadow._asset_name
        ):
            pixel_size = cast(bpy.types.NodeSocketFloat, node.inputs["Pixel Size"])
            if not pixel_size.is_linked:
                pixel_size.default_value = _pixel_size(scene)


def _annotations_image() -> bpy.types.Image:
    """The placeholder image annotations are drawn into, created on demand."""
    image = bpy.data.images.get(annotations_image)
    if image is None:
        image = bpy.data.images.new(annotations_image, 1, 1)
    return image


class CompositorTree(compositor.CompositorTree):
    """Builder for the scene's compositor node tree.

    Mirrors :class:`~molecularnodes.entities.base.MolecularTree`: use it as a
    context manager to append nodes, or :meth:`reset` to start from a clean
    ``Render Layers -> output`` graph and build the post-processing chain
    yourself with ``nodebpy.compositor`` nodes.

    ```python
    from nodebpy import compositor as c

    with canvas.compositor.reset() as (image, output):
        image >> c.Glare.bloom() >> output
    canvas.compositor.add_annotations()
    ```

    :meth:`reset` discards the annotation overlay along with the rest of the
    tree, which :meth:`add_annotations` restores.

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

    def add_annotations(self) -> None:
        """Composite Molecular Nodes annotations on top of the current output.

        Alpha-composites the ``mn_annotations`` image over whatever currently
        feeds the output. Annotations are opt-in: :meth:`reset` clears them, so
        call this after building a custom compositor chain to draw them on top.
        """
        with self:
            output = self.output
            links = _links(output.socket)
            source = links[0].from_socket if links else None
            if source is None:
                source = self._render_layers_node().outputs["Image"]
            annotations = c.Image(image=_annotations_image())
            c.AlphaOver(self._wrap(source), annotations, 1.0) >> output

    def _remove_composites(self) -> None:
        """Remove any ``Illustrate`` node already in the tree, along with the
        ``Cone Shadow`` feeding it, handing its consumers back the rendered
        image, so :meth:`illustrate` replaces rather than stacks. Call inside
        ``with self``."""
        rl_node = self._render_layers_node()
        for node in list(self.tree.nodes):
            if (
                not isinstance(node, bpy.types.CompositorNodeGroup)
                or node.node_tree is None
            ):
                continue
            if node.node_tree.name != Illustrate._asset_name:
                continue
            for link in _links(node.inputs["Shadow"]):
                upstream = link.from_node
                if (
                    isinstance(upstream, bpy.types.CompositorNodeGroup)
                    and upstream.node_tree is not None
                    and upstream.node_tree.name == ConeShadow._asset_name
                ):
                    self.tree.nodes.remove(upstream)
            consumers = [
                to_socket
                for output in node.outputs
                for link in _links(output)
                if (to_socket := link.to_socket) is not None
            ]
            for to_socket in consumers:
                self.tree.links.new(rl_node.outputs["Image"], to_socket)
            self.tree.nodes.remove(node)

    def illustrate(
        self,
        *,
        shading: Literal["cone", "ao", "shadow"] | None = "cone",
        outline: bool = True,
        outline_normals: bool = False,
        id_pass: str | None = None,
        **inputs,
    ) -> Illustrate:
        """Insert an ``Illustrate`` node between Render Layers and whatever
        currently consumes the rendered image.

        Enables the render passes the node reads (depth, plus the normal pass
        for ``outline_normals`` and the chosen shading pass) on the view
        layer, adds the node group with its inputs linked to the Render Layers
        node, and re-routes every existing consumer of the rendered image (the
        annotation overlay, or the output itself) to read from it instead.
        Calling it again replaces the node.

        With ``shading="cone"`` the shading comes from a ``Cone Shadow`` node,
        David Goodsell's conical soft shadow computed from the depth pass
        alone, whose ``Pixel Size`` is set from the camera. It needs no
        lighting, so pair it with the ``Flat`` material
        (``mol.add_style("cartoon", material=mn.material.Flat())``) for
        Illustrate-style renders.

        ```python
        node = canvas.compositor.illustrate(shading="cone", outline=True)
        node.i.outline_size.default_value = 3
        node.i.outline_color.default_value = (0.1, 0.1, 0.2, 1.0)
        ```

        Depth outlines fire on every atom of an all-atom style. For lines
        between chains instead, have the material write an ID to an AOV and name
        it with ``id_pass``:

        ```python
        material = mn.material.Flat()
        material.add_aov("chain_id")
        mol.add_style("spheres", material=material)
        canvas.compositor.illustrate(outline=False, id_pass="chain_id")
        ```

        Parameters
        ----------
        shading : {"cone", "ao", "shadow"} or None, default "cone"
            What darkens the image: a ``Cone Shadow`` from the depth pass, the
            ambient occlusion pass, the shadow pass (EEVEE only; Cycles has no
            Shadow pass), or ``None`` for no shading at all.
        outline : bool, default True
            Draw lines where the depth changes sharply, from the ``Depth
            Outline`` node inside the group.
        outline_normals : bool, default False
            Also draw lines where the surface normal changes sharply; enables
            the normal pass.
        id_pass : str, optional
            Name of a float AOV to draw lines between its regions, through the
            ``ID Outline`` panel of the node. Declares the AOV on the view layer;
            a material must write to it (:func:`molecularnodes.material.add_aov`).
            Keep neighbouring IDs close: the pixel filter blends IDs along
            edges, so a large gap between them draws a heavier line.
        **inputs
            Any other input of the node by its Python name, for example
            ``outline_size=3`` or ``background=True``.

        Returns
        -------
        Illustrate
            The node handle; tweak its inputs afterwards through ``node.i``.
        """
        if shading is not None and shading not in _SHADING_SOURCES:
            raise ValueError(
                f"Unknown shading source {shading!r}; "
                f"expected one of {sorted(_SHADING_SOURCES)} or None."
            )
        view_layer = self._scene.view_layers[0]
        view_layer.use_pass_z = True
        if outline_normals:
            view_layer.use_pass_normal = True
        if shading is not None:
            pass_attr, accessor = _SHADING_SOURCES[shading]
            setattr(view_layer, pass_attr, True)
        if id_pass is not None:
            add_view_layer_aov(view_layer, id_pass, "VALUE")

        with self:
            self._remove_composites()
            rl_node = self._render_layers_node()
            render = c.RenderLayers._from_node(rl_node)
            links: dict[str, Any] = {}
            if outline_normals:
                links["normal"] = render.o.normal
            if id_pass is not None:
                links["id"] = rl_node.outputs[id_pass]
                links["id_outline"] = True
            if shading == "cone":
                links["shadow"] = ConeShadow(
                    depth=render.o.depth,
                    # the cone test compares against the depth pass, in world units
                    pixel_size=_pixel_size(self._scene),
                )
            elif shading is not None:
                if accessor not in {
                    s.name.lower().replace(" ", "_")
                    for s in rl_node.outputs
                    if s.enabled
                }:
                    raise ValueError(
                        f"The {shading!r} shading pass is not available with the "
                        f"{self._scene.render.engine} engine; the Shadow pass is EEVEE only."
                    )
                links["shadow"] = getattr(render.o, accessor)
            node = Illustrate(
                image=render.o.image,
                alpha=render.o.alpha,
                depth=render.o.depth,
                shading=shading is not None,
                outline=outline,
                outline_normals=outline_normals,
                **links,
                **inputs,
            )
            self._insert_after_render(node)
        return node


def setup_compositor(scene: bpy.types.Scene) -> CompositorTree:
    """Prepare the scene compositor with the default annotation overlay."""
    # lock interface when rendering
    scene.render.use_lock_interface = True
    tree = CompositorTree(scene)
    with tree.reset():
        pass
    tree.add_annotations()
    return tree
