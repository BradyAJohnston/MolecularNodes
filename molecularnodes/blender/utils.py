import json
import typing
from collections.abc import Callable, Generator
from contextlib import contextmanager
from pathlib import Path
import bmesh
import bpy
from ..scenebpy.geometry import evaluated_points as evaluated_points


def path_resolve(path: str | Path) -> Path:
    if isinstance(path, str):
        return Path(bpy.path.abspath(path))
    elif isinstance(path, Path):
        return Path(bpy.path.abspath(str(path)))
    else:
        raise ValueError(f"Unable to resolve path: {path}")


def resolve_file_path(path: str | Path, label: str = "File") -> Path:
    """Resolve a file path property to an existing file.

    Shared by the import operators: an empty or non-existent path is caught here
    with a user-facing message, rather than letting a reader further down fail on
    a directory or missing file with an obscure traceback.

    Parameters
    ----------
    path : str | Path
        The (possibly Blender-relative, ``//``-prefixed) path to resolve.
    label : str, optional
        Name for the path in error messages, e.g. ``"Topology"``.

    Returns
    -------
    Path
        The resolved absolute path.

    Raises
    ------
    ValueError
        If the path is empty or does not point at an existing file.
    """
    if not str(path).strip():
        raise ValueError(f"{label} path is empty")
    resolved = path_resolve(path)
    if not resolved.is_file():
        raise ValueError(f"{label} not found: '{resolved}'")
    return resolved


def set_obj_active(
    obj: bpy.types.Object, context: bpy.types.Context | None = None
) -> None:
    if not context:
        context = bpy.context

    context.view_layer.objects.active = obj  # type: ignore


def set_object_visibility(object: bpy.types.Object, visible: bool) -> None:
    """Set visibility of Blender object"""
    view_layer = bpy.context.view_layer
    if view_layer is None or object.name not in view_layer.objects:
        return
    try:
        object.hide_set(not visible)
        # obj.hide_viewport = hide
        # icon incorrect, but causes blender bug for volumes with above
        object.hide_render = not visible
    except RuntimeError:
        # Keyframing object visibility can at times lead to:
        # RuntimeError: Object can't be hidden because it is not in View Layer 'ViewLayer'!
        pass


def viewport_tag_redraw() -> None:
    """Tag all the viewport areas for a redraw"""
    window_manager = bpy.context.window_manager
    assert window_manager is not None
    for window in window_manager.windows:
        for area in window.screen.areas:
            if area.type == "VIEW_3D":
                area.tag_redraw()


def get_viewport_region_from_context(context) -> tuple:
    """Get the 3D viewport region and region data from context"""
    region = context.region
    rv3d = None
    if context.space_data is None:
        return (region, rv3d)
    if not context.space_data.region_quadviews:
        rv3d = context.space_data.region_3d
    else:
        # handle quadview case
        if context.area.type != "VIEW_3D" or context.space_data.type != "VIEW_3D":
            return (region, rv3d)
        i = -1
        for region in context.area.regions:
            if region.type == "WINDOW":
                i += 1
                if context.region == region:
                    break
        else:
            return (region, rv3d)
        rv3d = context.space_data.region_quadviews[i]
    return (region, rv3d)


@contextmanager
def new_bmesh() -> Generator[bmesh.types.BMesh]:
    # create a new bmesh
    bm = bmesh.new()
    try:
        # return the new bmesh
        yield bm
    finally:
        # free bmesh
        bm.free()


def annotated_props(cls):
    """Class decorator letting Blender properties be declared with a Python type.

    Properties written as ``name: Annotated[int, IntProperty(...)]`` give type
    checkers the type, while Blender only registers a bare ``IntProperty(...)``
    annotation. This unwraps each ``Annotated`` to its property before
    ``bpy.utils.register_class`` reads the class annotations.
    """
    for name, annotation in list(cls.__annotations__.items()):
        if typing.get_origin(annotation) is typing.Annotated:
            cls.__annotations__[name] = annotation.__metadata__[0]
    return cls


class JSONProperty[T]:
    """A value stored as JSON in a hidden ``StringProperty`` of a property group.

    ``chain_ids = JSONProperty[list[str]]("internal_chain_ids", list)`` reads and
    writes ``internal_chain_ids`` as JSON. An empty string reads as
    ``default()``, and setting ``None`` clears it. Each read decodes a new
    object, so changing the returned value doesn't store it: set it again.
    """

    def __init__(self, attr: str, default: Callable[[], T]):
        self.attr = attr
        self.default = default

    @typing.overload
    def __get__(self, obj: None, objtype: type) -> "JSONProperty[T]": ...

    @typing.overload
    def __get__(self, obj: object, objtype: type | None = None) -> T: ...

    def __get__(self, obj, objtype=None):
        if obj is None:
            return self
        text: str = getattr(obj, self.attr)
        if not text:
            return self.default()
        if not text.startswith(("[", "{")):
            # lists saved before they were stored as JSON were joined with commas
            return text.split(",")
        return json.loads(text)

    def __set__(self, obj: object, value: T | None) -> None:
        setattr(obj, self.attr, "" if value is None else json.dumps(value))
