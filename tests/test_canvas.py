import bpy
import MDAnalysis as mda
import numpy as np
import pytest
from PIL import Image as PILImage
import molecularnodes as mn
from .constants import data_dir
from .utils import scene, view_layer


@pytest.fixture
def canvas():
    return mn.scene.base.Canvas()


@pytest.fixture()
def universe():
    topo = data_dir / "md_ppr/box.gro"
    traj = data_dir / "md_ppr/first_5_frames.xtc"
    return mda.Universe(topo, traj)


def test_resolution(canvas):
    # Test getting and setting resolution
    canvas.resolution = (1920, 1080)
    assert canvas.resolution == (1920, 1080)


def test_flat_settings(canvas):
    canvas.samples = 12
    assert canvas.samples == 12
    canvas.frame = 7
    assert canvas.frame == 7
    canvas.frame_range = (3, 42)
    assert canvas.frame_range == (3, 42)
    canvas.render_scale = 50
    assert canvas.render_scale == 50
    canvas.exposure = 0.25
    assert canvas.exposure == pytest.approx(0.25)
    canvas.gamma = 1.2
    assert canvas.gamma == pytest.approx(1.2)


def test_passes(canvas):
    canvas.passes = ["combined", "z", "mist"]
    assert set(canvas.passes) == {"combined", "z", "mist"}
    with pytest.raises(ValueError):
        canvas.passes = ["not_a_pass"]


def test_world(canvas):
    canvas.world.background = (0.1, 0.2, 0.3, 1.0)
    assert tuple(canvas.background) == pytest.approx((0.1, 0.2, 0.3, 1.0))
    canvas.world.hdri_strength = 1.5
    assert canvas.world.hdri_strength == pytest.approx(1.5)


def test_init_view_transform_background():
    canvas = mn.Canvas(view_transform="Standard", background=(1, 1, 1, 1))
    assert canvas.view_transform == "Standard"
    assert tuple(canvas.background) == pytest.approx((1, 1, 1, 1))

    # left out, the preset's settings are kept
    canvas = mn.Canvas(template="Molecular Nodes")
    assert canvas.view_transform == "AgX"


def test_standard_view_transform_clears_look():
    canvas = mn.Canvas(template="Molecular Nodes")
    assert canvas.look != "None"
    canvas.view_transform = "Standard"
    assert canvas.look == "None"

    # a look chosen afterwards is kept, and other view transforms leave it alone
    canvas.look = "Medium High Contrast"
    assert canvas.look == "Medium High Contrast"
    canvas.view_transform = "Filmic"
    assert canvas.look == "Medium High Contrast"


def test_khronos_view_transform_clears_look():
    canvas = mn.Canvas(template="Molecular Nodes")
    assert canvas.look != "None"
    canvas.view_transform = "khronos"
    assert canvas.look == "None"


def test_init_look():
    # applied after the view transform, which would clear it
    canvas = mn.Canvas(
        template="Molecular Nodes", view_transform="khronos", look="High Contrast"
    )
    assert canvas.view_transform == "Khronos PBR Neutral"
    assert canvas.look == "High Contrast"

    # left out, the preset's look is kept; None removes it
    assert mn.Canvas(template="Molecular Nodes").look != "None"
    canvas = mn.Canvas(template="Molecular Nodes", look=None)
    assert canvas.view_transform == "AgX"
    assert canvas.look == "None"


def test_look_takes_names_without_the_view_transform_prefix():
    canvas = mn.Canvas(template="Molecular Nodes", look="High Contrast")
    assert canvas.look == "AgX - High Contrast"
    canvas.look = "AgX - Punchy"
    assert canvas.look == "AgX - Punchy"
    canvas.look = None
    assert canvas.look == "None"
    canvas.look = "Punchy"
    with pytest.raises(TypeError, match='"Nonsense" not found'):
        canvas.look = "Nonsense"
    assert canvas.look == "AgX - Punchy"


def test_pixel_size_uses_longer_edge():
    canvas = mn.Canvas(resolution=(100, 200))
    canvas.camera.orthographic = True
    canvas.camera.ortho_scale = 40
    assert canvas.camera.ortho_scale == pytest.approx(40)
    assert canvas.pixel_size == pytest.approx(0.2)

    canvas.render_scale = 50
    assert canvas.pixel_size == pytest.approx(0.4)


def test_camera_orthographic():
    canvas = mn.Canvas()
    assert canvas.camera.orthographic is False
    canvas.camera.orthographic = True
    assert canvas.camera.camera_data.type == "ORTHO"
    canvas.camera.orthographic = False
    assert canvas.camera.camera_data.type == "PERSP"


def test_load_blend():
    # Test loading a .blend file
    file = data_dir / "blendfiles/suzanne.blend"
    assert not bpy.data.objects.get("Suzanne")
    canvas = mn.Canvas(template=file)
    assert bpy.data.objects.get("Suzanne")
    canvas.load_preset(None)
    assert not bpy.data.objects.get("Suzanne")
    assert bpy.data.objects.get("Cube")
    canvas.load(file)
    assert bpy.data.objects.get("Suzanne")
    with pytest.raises(ValueError):
        mn.Canvas(template="x")


def test_animation_settings(canvas):
    # Test FPS
    canvas.fps = 30
    assert canvas.fps == 30

    # Test frame range
    canvas.frame_start = 1
    canvas.frame_end = 250
    assert canvas.frame_start == 1
    assert canvas.frame_end == 250


def test_look_at_object(canvas):
    # Create test object
    bpy.ops.mesh.primitive_cube_add()
    test_obj = bpy.context.active_object
    assert test_obj is not None

    # Test looking at a plain Blender object
    canvas.look_at(test_obj)

    # Cleanup
    bpy.data.objects.remove(test_obj, do_unlink=True)


def test_look_at_views(canvas, universe):
    t1 = mn.Molecule(universe)

    # save views for later framing
    # view of resid 1
    v1 = t1.get_view(selection="resid 1")
    # view of resid 1 at trajectory frame 3
    v13 = t1.get_view(selection="resid 1", frame=3)
    # view of resid 2
    v2 = t1.get_view(selection="resid 2")
    # view of whole trajectory
    v0 = t1.get_view()

    camera = scene().camera
    assert camera is not None
    initial_location = camera.location.copy()

    # frame v1 (resid 1 of trajectory)
    canvas.look_at(v1)
    l1 = camera.location.copy()
    assert l1 != initial_location
    # frame v13 (resid 1 of trajectory at frame 3)
    canvas.look_at(v13)
    l13 = camera.location.copy()
    assert l13 != l1
    # frame v2 (resid 2 of trajectory)
    canvas.look_at(v2)
    l2 = camera.location.copy()
    assert l2 != l1 and l2 != l13
    # frame whole trajectory
    canvas.look_at(v0)
    l0 = camera.location.copy()
    assert l0 != initial_location

    # looking at the entity itself dispatches through its current view
    canvas.look_at(t1)
    assert (camera.location - l0).length < 1e-6

    # test different viewpoints
    canvas.look_at(v1, viewpoint="front")
    r1f = camera.rotation_euler.copy()
    canvas.look_at(v1, viewpoint="back")
    r1b = camera.rotation_euler.copy()
    assert r1f != r1b

    # a custom viewpoint is an XYZ Euler rotation in degrees
    canvas.look_at(v1, viewpoint=(90, 0, -45))
    assert canvas.camera.rotation == pytest.approx((90, 0, -45), abs=1e-3)

    # test framing multiple views
    # frame v1 and v2 (resid 1 and resid 2 of trajectory)
    canvas.look_at(v1 + v2)
    l12 = camera.location.copy()
    assert l12 != l1 and l12 != l2

    # test camera lens (zoom in and out)
    # location should not change until re-framed
    canvas.camera.lens = 35
    l3 = camera.location.copy()
    assert l3 == l12
    canvas.camera.lens = 85
    l4 = camera.location.copy()
    assert l4 == l3 and l4 == l12


def test_load_preset_rebinds(canvas):
    # the world and compositor builders are bound to the scene's node trees,
    # so they must be rebound after the scene is replaced
    canvas.world.background = (1.0, 0.0, 0.0, 1.0)
    _ = canvas.compositor.tree
    canvas.load_preset()
    # builders work again and the annotation compositor is re-created
    canvas.world.background = (0.0, 1.0, 0.0, 1.0)
    assert tuple(canvas.background) == pytest.approx((0.0, 1.0, 0.0, 1.0))
    assert canvas.scene.compositing_node_group is not None
    bl_idnames = [n.bl_idname for n in canvas.compositor.tree.nodes]
    assert "CompositorNodeAlphaOver" in bl_idnames


def test_engine_syncs_with_scene(canvas):
    # an engine switch made outside of the Canvas is reflected, without the
    # constructor defaults overwriting the scene's settings
    canvas.scene.render.engine = "CYCLES"
    canvas.scene.cycles.samples = 7
    assert isinstance(canvas.engine, mn.scene.Cycles)
    assert canvas.samples == 7
    canvas.scene.render.engine = "BLENDER_EEVEE"
    assert isinstance(canvas.engine, mn.scene.EEVEE)


def test_engine_settings_applied_on_activation(canvas):
    # constructing an engine stores its settings without touching the scene;
    # they are applied when the engine is activated on the Canvas
    engine = mn.scene.Cycles(samples=1234, device="CPU")
    assert canvas.scene.cycles.samples != 1234
    canvas.engine = engine
    assert canvas.scene.render.engine == "CYCLES"
    assert canvas.samples == 1234
    assert canvas.engine.device == "CPU"


@pytest.fixture
def render_canvas():
    # cheapest possible renders: tiny resolution, Cycles with a single sample
    # (EEVEE requires a GPU that GHA runners don't have access to). CPU
    # explicitly - both for rendering and for the render-time compositor,
    # which defaults to GPU in Blender 5.x - as the CI runners have no GPU
    canvas = mn.Canvas(resolution=(32, 32))
    canvas.engine = mn.scene.Cycles(samples=1, device="CPU")
    canvas.compositor.device = "CPU"
    return canvas


def test_standard_renders_specified_colors(render_canvas, tmp_path):
    render_canvas.view_transform = "Standard"
    render_canvas.background = (0.5, 0.25, 0.1, 1.0)
    out = tmp_path / "color.png"
    render_canvas.snapshot(out)
    pixel = np.asarray(PILImage.open(out).convert("RGB"))[16, 16]
    # the sRGB encoding of the linear background
    assert pixel == pytest.approx((188, 137, 89), abs=2)


def test_snapshot(render_canvas, tmp_path):
    out = tmp_path / "snapshot.png"
    render_canvas.frame = 3
    image = render_canvas.snapshot(out, frame=7, render_scale=50)
    # saved to the given path as a PNG
    assert out.read_bytes()[:8] == b"\x89PNG\r\n\x1a\n"
    # the current frame is restored after rendering a different frame
    assert render_canvas.frame == 3
    # render_scale is restored
    assert render_canvas.render_scale == 100
    # returns a displayable image when IPython is available
    if mn.scene.base.Image is not None:
        assert isinstance(image, mn.scene.base.Image)


def test_max_render_samples(render_canvas, tmp_path, monkeypatch):
    # MN_MAX_RENDER_SAMPLES caps the samples of each render, restoring the
    # engine's own settings afterwards
    render_canvas.engine.samples = 64
    render_canvas.scene.eevee.taa_render_samples = 64
    seen = []

    def _on_render(scene, *args):
        seen.append((scene.cycles.samples, scene.eevee.taa_render_samples))

    monkeypatch.setenv("MN_MAX_RENDER_SAMPLES", "2")
    bpy.app.handlers.render_pre.append(_on_render)
    try:
        render_canvas.snapshot(tmp_path / "snapshot.png")
        render_canvas.animation(tmp_path / "anim.gif", frame_start=1, frame_end=2)
    finally:
        bpy.app.handlers.render_pre.remove(_on_render)
    assert seen and all(samples == (2, 2) for samples in seen)
    assert render_canvas.engine.samples == 64
    assert render_canvas.scene.eevee.taa_render_samples == 64


def test_snapshot_non_displayable_format(render_canvas, tmp_path):
    out = tmp_path / "snapshot.tif"
    # TIFF renders and saves fine but can't be embedded in a notebook
    image = render_canvas.snapshot(out, file_format="TIFF")
    assert out.stat().st_size > 0
    assert image is None


def test_animation_mp4(render_canvas, tmp_path):
    out = tmp_path / "animation.mp4"
    original_fps = render_canvas.fps
    video = render_canvas.animation(out, frame_start=1, frame_end=3, fps=12)
    # an ftyp box marks an MP4 container
    assert out.read_bytes()[4:8] == b"ftyp"
    # the fps override is restored
    assert render_canvas.fps == original_fps
    if mn.scene.base.Video is not None:
        assert isinstance(video, mn.scene.base.Video)


def test_animation_gif(render_canvas, tmp_path):
    PILImage = pytest.importorskip("PIL.Image")
    out = tmp_path / "animation.gif"
    # animate the exposure so the frames differ, otherwise pillow merges
    # identical consecutive frames into one
    scene = render_canvas.scene
    scene.view_settings.exposure = -10
    scene.keyframe_insert(data_path="view_settings.exposure", frame=1)
    scene.view_settings.exposure = 10
    scene.keyframe_insert(data_path="view_settings.exposure", frame=3)
    image = render_canvas.animation(out, frame_start=1, frame_end=3)
    assert out.read_bytes()[:6] in (b"GIF87a", b"GIF89a")
    with PILImage.open(out) as gif:
        assert gif.n_frames == 3
    if mn.scene.base.Image is not None:
        assert isinstance(image, mn.scene.base.Image)


def test_record_mp4(render_canvas, tmp_path):
    out = tmp_path / "recorded.mp4"
    movie = render_canvas.record(fps=12)
    for exposure in (-2.0, 0.0, 2.0):
        render_canvas.exposure = exposure
        movie.render()
    assert len(movie) == 3
    assert all(frame.exists() for frame in movie.frames)
    video = movie.finalize(out)
    # an ftyp box marks an MP4 container
    assert out.read_bytes()[4:8] == b"ftyp"
    if mn.scene.base.Video is not None:
        assert isinstance(video, mn.scene.base.Video)
    # the recorder stays usable after finalizing
    movie.render()
    assert len(movie) == 4


def test_record_gif(render_canvas, tmp_path):
    PILImage = pytest.importorskip("PIL.Image")
    out = tmp_path / "recorded.gif"
    movie = render_canvas.record()
    # the frames must differ, otherwise pillow merges identical consecutive
    # frames into one
    for exposure in (-10.0, 10.0):
        render_canvas.exposure = exposure
        movie.render()
    movie.finalize(out, fps=5)
    assert out.read_bytes()[:6] in (b"GIF87a", b"GIF89a")
    with PILImage.open(out) as gif:
        assert gif.n_frames == 2


def test_record_context_manager(render_canvas, tmp_path):
    out = tmp_path / "recorded.mp4"
    with render_canvas.record(out, fps=12) as movie:
        movie.render()
        movie.render()
    # a clean exit finalized to the path given up front
    assert out.read_bytes()[4:8] == b"ftyp"


def test_record_frames_dir(render_canvas, tmp_path):
    frames_dir = tmp_path / "frames"
    movie = render_canvas.record(frames_dir=frames_dir)
    movie.render()
    movie.render()
    assert sorted(p.name for p in frames_dir.iterdir()) == ["00000.png", "00001.png"]
    # frames in a user-given directory outlive the recorder
    del movie
    assert sorted(p.name for p in frames_dir.iterdir()) == ["00000.png", "00001.png"]


def test_record_resume(render_canvas, tmp_path):
    frames_dir = tmp_path / "frames"
    movie = render_canvas.record(frames_dir=frames_dir)
    movie.render()
    movie.render()
    mtimes = {p.name: p.stat().st_mtime_ns for p in frames_dir.iterdir()}

    # re-running the loop with overwrite=False reuses the existing frames
    # untouched and renders only the missing third one
    resumed = render_canvas.record(frames_dir=frames_dir, overwrite=False)
    for _ in range(3):
        resumed.render()
    assert len(resumed) == 3
    assert sorted(p.name for p in frames_dir.iterdir()) == [
        "00000.png",
        "00001.png",
        "00002.png",
    ]
    for name, mtime in mtimes.items():
        assert (frames_dir / name).stat().st_mtime_ns == mtime

    # frames reused from disk are size-checked as they actually are, so a
    # resolution change between runs is caught on the first fresh render
    render_canvas.resolution = (64, 64)
    mismatched = render_canvas.record(frames_dir=frames_dir, overwrite=False)
    for _ in range(3):
        mismatched.render()
    with pytest.raises(ValueError, match="must share"):
        mismatched.render()


def test_record_validation(render_canvas):
    movie = render_canvas.record()
    with pytest.raises(RuntimeError, match="No frames"):
        movie.finalize()
    movie.render()
    # frames rendered at a different size are rejected
    render_canvas.resolution = (64, 64)
    with pytest.raises(ValueError, match="must share"):
        movie.render()
    # resuming needs somewhere persistent to resume from
    with pytest.raises(ValueError, match="requires frames_dir"):
        render_canvas.record(overwrite=False)


def test_animation_validation(canvas):
    with pytest.raises(ValueError, match="cannot be less than"):
        canvas.animation(frame_start=10, frame_end=5)
    with pytest.raises(ValueError, match="must be either"):
        canvas.animation(frame_start=1, frame_end=2, format="AVI")


def test_compositor_settings(canvas):
    comp = canvas.compositor
    # values are case-insensitive and write through to the scene
    comp.device = "cpu"
    assert comp.device == "CPU"
    assert canvas.scene.render.compositor_device == "CPU"
    comp.precision = "full"
    assert comp.precision == "FULL"
    comp.denoise_device = "cpu"
    assert comp.denoise_device == "CPU"
    comp.denoise_preview_quality = "fast"
    assert comp.denoise_preview_quality == "FAST"
    comp.denoise_final_quality = "balanced"
    assert comp.denoise_final_quality == "BALANCED"
    # invalid values are rejected by Blender's enum validation
    with pytest.raises(TypeError):
        comp.device = "TPU"


def test_compositor_setup(canvas):
    # the default compositor composites the annotations image on top of the
    # render with an Alpha Over node feeding the group output
    node_tree = canvas.scene.compositing_node_group
    assert node_tree is not None
    bl_idnames = [n.bl_idname for n in node_tree.nodes]
    assert "CompositorNodeRLayers" in bl_idnames
    assert "CompositorNodeAlphaOver" in bl_idnames
    assert "CompositorNodeImage" in bl_idnames

    alpha_over = next(
        n for n in node_tree.nodes if n.bl_idname == "CompositorNodeAlphaOver"
    )
    output_node = node_tree.nodes["Group Output"]
    assert alpha_over.outputs["Image"].links[0].to_node == output_node

    # the annotations image is the foreground composited on top
    image_node = next(
        n for n in node_tree.nodes if n.bl_idname == "CompositorNodeImage"
    )
    assert image_node.image.name == mn.scene.compositor.annotations_image


def test_compositor_reset_and_annotations(canvas):
    from nodebpy import compositor as c

    # reset clears everything (including annotations) back to render -> output
    with canvas.compositor.reset() as (image, output):
        image >> c.Glare(type="Bloom") >> output
    bl_idnames = [n.bl_idname for n in canvas.compositor.tree.nodes]
    assert "CompositorNodeGlare" in bl_idnames
    assert "CompositorNodeAlphaOver" not in bl_idnames  # annotations were cleared

    # annotations are opt-in after a reset
    canvas.compositor.add_annotations()
    bl_idnames = [n.bl_idname for n in canvas.compositor.tree.nodes]
    assert "CompositorNodeAlphaOver" in bl_idnames


def test_clear_removes_content_but_keeps_lighting(fetch, canvas):
    "clear() removes content objects, not just the Molecular Nodes entities."
    cube = bpy.data.objects.new("UserCube", bpy.data.meshes.new("UserCubeMesh"))
    collection = bpy.context.collection
    assert collection is not None
    collection.objects.link(cube)
    fetch("4ozs").add_style("cartoon")

    canvas.clear()
    remaining = {obj.name: obj.type for obj in bpy.data.objects}
    # the molecule, the user's cube and the focal point empty are content and go
    assert "4ozs" not in remaining
    assert "UserCube" not in remaining
    assert "focal_point" not in remaining
    # the camera and lights are how the scene is rendered, and stay
    assert set(remaining.values()) == {"CAMERA", "LIGHT"}
    assert canvas.scene.camera is not None
    assert len(mn.session.get_session().entities) == 0


def test_clear_preserves_lighting_in_the_render(fetch, canvas):
    "Removing the lights would silently flatten every subsequent render."
    lights_before = [o.name for o in bpy.data.objects if o.type == "LIGHT"]
    fetch("4ozs").add_style("cartoon")
    canvas.clear()
    assert [o.name for o in bpy.data.objects if o.type == "LIGHT"] == lights_before


def test_clear_keeps_render_settings_and_world(fetch, canvas):
    canvas.engine = "CYCLES"
    canvas.resolution = (400, 300)
    canvas.samples = 8
    world = canvas.scene.world
    fetch("4ozs").add_style("cartoon")

    canvas.clear()
    assert canvas.resolution == (400, 300)
    assert canvas.samples == 8
    assert canvas.scene.render.engine == "CYCLES"
    assert canvas.scene.world == world
    assert canvas.scene.compositing_node_group is not None


def test_clear_does_not_leak_datablocks(fetch, canvas):
    """A style leaves >100 node groups behind, which used to accumulate.

    Only a recursive purge collects them, as they hang off the object's
    modifier tree rather than being directly orphaned.
    """
    fetch("4ozs").add_style("cartoon")
    canvas.clear()
    baseline = (len(bpy.data.node_groups), len(bpy.data.meshes))

    for _ in range(3):
        fetch("4ozs").add_style("cartoon")
        canvas.clear()
        assert (len(bpy.data.node_groups), len(bpy.data.meshes)) == baseline


def test_load_preset_restores_the_preset_scene(canvas):
    canvas.clear()
    assert "focal_point" not in {obj.name for obj in bpy.data.objects}

    canvas.load_preset()
    names = {obj.name for obj in bpy.data.objects}
    assert {"Camera", "Sun", "Sun.001", "Sun.002", "focal_point"} <= names


def test_load_preset_prunes_dangling_entities(fetch, canvas):
    "Objects do not survive the scene swap, so their entities must not either."
    fetch("4ozs").add_style("cartoon")
    assert len(mn.session.get_session().entities) == 1

    canvas.load_preset()
    assert len(mn.session.get_session().entities) == 0


def test_clear_survives_an_externally_deleted_object(fetch, canvas):
    "Deleting a molecule from the outliner used to make clear() raise."
    mol = fetch("4ozs").add_style("cartoon")
    bpy.data.objects.remove(mol.object, do_unlink=True)
    assert len(mn.session.get_session().entities) == 1

    canvas.clear()
    assert len(mn.session.get_session().entities) == 0


def test_clear_leaves_other_scenes_alone(fetch, canvas):
    "clear() empties this canvas's scene, not every scene in the file."
    other = bpy.data.scenes.new("OtherScene")
    cube = bpy.data.objects.new("OtherCube", bpy.data.meshes.new("OtherCubeMesh"))
    other.collection.objects.link(cube)
    fetch("4ozs").add_style("cartoon")

    canvas.clear()
    assert "4ozs" not in canvas.scene.objects
    assert "OtherCube" in other.objects
    bpy.data.scenes.remove(other)


def test_canvas_loads_the_preset_into_an_empty_scene():
    "The out-of-the-box lighting still arrives on a first Canvas()."
    canvas = mn.Canvas()
    names = {obj.name for obj in canvas.scene.objects}
    assert {"Camera", "Sun", "Sun.001", "Sun.002", "focal_point"} <= names


def test_canvas_rerun_does_not_wipe_the_scene(fetch, canvas):
    """Re-running `mn.Canvas()` used to destroy every molecule silently.

    A notebook cell doing exactly this re-runs on its own in marimo.
    """
    mol = fetch("4ozs").add_style("cartoon")
    session = mn.session.get_session()
    assert session.n_items == 1

    again = mn.Canvas()
    assert session.n_items == 1
    assert mol.name == "4ozs"  # the handle is still live, not LinkedObjectError
    assert again.scene == canvas.scene


def test_canvas_rerun_keeps_a_custom_compositor(fetch, canvas):
    "Binding must not rebuild the compositor over the top of one already set up."
    from nodebpy import compositor as c

    with canvas.compositor.reset() as (image, output):
        image >> c.Glare() >> output
    fetch("4ozs").add_style("cartoon")

    again = mn.Canvas()
    assert "CompositorNodeGlare" in [n.bl_idname for n in again.compositor.tree.nodes]


def test_canvas_with_explicit_template_always_loads(fetch, canvas):
    "Asking for a template is asking for the scene it describes."
    fetch("4ozs").add_style("cartoon")
    assert mn.session.get_session().n_items == 1

    mn.Canvas(template="Molecular Nodes")
    assert mn.session.get_session().n_items == 0


def test_canvas_template_none_binds_to_the_current_scene(fetch, canvas):
    fetch("4ozs").add_style("cartoon")
    again = mn.Canvas(template=None)
    assert mn.session.get_session().n_items == 1
    assert again.scene == canvas.scene


def test_canvas_ignores_dangling_entities_when_deciding(fetch, canvas):
    "A molecule deleted from the outliner is not work worth preserving."
    mol = fetch("4ozs").add_style("cartoon")
    bpy.data.objects.remove(mol.object, do_unlink=True)

    again = mn.Canvas()
    assert "focal_point" in again.scene.objects
    assert mn.session.get_session().n_items == 0


def _camera_distance(canvas, points):
    return float(
        np.linalg.norm(np.asarray(points).mean(axis=0) - canvas.camera.camera.location)
    )


def test_look_at_accepts_any_number_of_points(fetch, canvas):
    """A target with more than 8 points used to silently empty the frame.

    `look_at` was annotated `list[tuple]` with no arity check, and anything but
    a bounding box put the subject a few pixels wide in the middle of nothing.
    """
    mol = fetch("4ozs").add_style("spheres", sphere="Mesh")
    points = np.asarray(mol.get_view())
    assert len(points) > 8

    canvas.look_at(points)
    offsets = points - np.asarray(canvas.camera.camera.location)
    depth = offsets @ canvas.camera.basis[2]
    assert (depth > 0).all(), "the subject ended up behind the camera"


def test_look_at_frames_what_is_drawn_not_the_whole_entity(fetch, canvas):
    "Styling one chain of four should frame that chain, not all four."
    mol = fetch("8H1B").add_style("cartoon", selection="chainID A")
    canvas.look_at(mol, viewpoint="front")
    on_chain = _camera_distance(canvas, mol.get_view("chainID A"))

    mol.add_style("cartoon")  # now the whole thing is drawn
    canvas.look_at(mol, viewpoint="front")
    on_everything = _camera_distance(canvas, mol.get_view("chainID A"))

    assert on_chain < on_everything


def test_get_view_is_not_stale_after_adding_a_style(fetch, canvas):
    """`bound_box` is evaluated geometry, and used to be read before the
    depsgraph had caught up - so the view depended on whether anything happened
    to have triggered an update."""
    mol = fetch("8H1B")
    mol.add_style("cartoon", selection="chainID A")

    before = np.asarray(mol.get_view())
    view_layer().update()
    after = np.asarray(mol.get_view())
    assert np.allclose(before.min(axis=0), after.min(axis=0))
    assert np.allclose(before.max(axis=0), after.max(axis=0))


def test_look_at_margin_moves_the_camera_back(fetch, canvas):
    mol = fetch("4ozs").add_style("cartoon")
    points = mol.get_view()

    distances = []
    for margin in (-0.1, 0.0, 0.2, 0.5):
        canvas.look_at(mol, viewpoint="front", margin=margin)
        distances.append(_camera_distance(canvas, points))
    assert distances == sorted(distances)


def test_look_at_frames_consistently_across_viewpoints(fetch, canvas):
    """Framing an axis-aligned box projected differently from each direction.

    Solving on the points themselves keeps the subject filling the frame from
    any angle - it can't be tight from one direction and loose from another.
    """
    mol = fetch("8H1B").add_style("cartoon")
    points = np.asarray(mol.get_view())

    filled = []
    for viewpoint in ("default", "front", "top", "left"):
        canvas.look_at(mol, viewpoint=viewpoint, margin=0.0)
        offsets = points - np.asarray(canvas.camera.camera.location)
        basis = canvas.camera.basis
        depth = offsets @ basis[2]
        left, right, bottom, top = canvas.camera.frame_bounds(canvas.scene)
        # the fraction of the frame the subject reaches on its widest axis
        filled.append(
            max(
                np.max(np.abs(offsets @ basis[0]) / depth) / max(right, -left),
                np.max(np.abs(offsets @ basis[1]) / depth) / max(top, -bottom),
            )
        )
    assert all(fill == pytest.approx(1.0, abs=1e-6) for fill in filled)


def test_look_at_rejects_targets_it_cannot_frame(canvas):
    with pytest.raises(ValueError, match=r"shape \(N, 3\)"):
        canvas.look_at([(1, 2), (3, 4)])
    with pytest.raises(ValueError, match=r"shape \(N, 3\)"):
        canvas.look_at([])


def test_look_at_extends_the_far_clip_to_reach_the_subject(fetch, canvas):
    "A subject beyond the far clip renders as nothing at all."
    mol = fetch("4ozs").add_style("cartoon")
    canvas.camera.clip_end = 0.1

    canvas.look_at(mol)
    points = np.asarray(mol.get_view())
    depth = (points - np.asarray(canvas.camera.camera.location)) @ canvas.camera.basis[
        2
    ]
    assert canvas.camera.clip_end >= depth.max()


@pytest.mark.parametrize(
    "style,kwargs",
    [
        ("cartoon", {}),
        ("spheres", {}),
        ("spheres", {"sphere": "Mesh"}),
        ("spheres", {"sphere": "Instance"}),
        ("ball_and_stick", {}),
        ("surface", {}),
    ],
)
def test_framing_covers_every_geometry_component(fetch, canvas, style, kwargs):
    """A style can render components an object never exposes through `data`.

    Spheres evaluate to an empty mesh with the real point cloud alongside it,
    and instanced styles put the geometry in an instances component - reading
    `obj.data` alone framed an empty scene.
    """
    mol = fetch("4ozs").add_style(style, **kwargs)
    points = np.asarray(mol.get_view())
    assert len(points) > 8

    # bounds Blender reports for the object cover every component it draws
    bounds = np.array([corner[:] for corner in mol.object.bound_box])
    extent = points.max(axis=0) - points.min(axis=0)
    # framing is allowed to be a little generous, never short
    assert (extent >= (bounds.max(axis=0) - bounds.min(axis=0)) - 1e-4).all()


def test_spheres_are_framed_by_their_surface_not_their_centres(fetch, canvas):
    "Framing the centres cuts the outermost spheres in half at the frame edge."
    mol = fetch("4ozs").add_style("spheres")
    points = np.asarray(mol.get_view())
    centres = mol._world_positions(mol.atoms)

    extent = points.max(axis=0) - points.min(axis=0)
    centre_extent = centres.max(axis=0) - centres.min(axis=0)
    assert (extent > centre_extent).all()


def test_look_at_leaves_breathing_room_by_default(fetch, canvas):
    "The default margin keeps the subject off the edge of the frame."
    mol = fetch("4ozs").add_style("cartoon")
    points = np.asarray(mol.get_view())

    canvas.look_at(mol, viewpoint="front")
    offsets = points - np.asarray(canvas.camera.camera.location)
    basis = canvas.camera.basis
    depth = offsets @ basis[2]
    left, right, bottom, top = canvas.camera.frame_bounds(canvas.scene)
    filled = max(
        np.max(np.abs(offsets @ basis[0]) / depth) / max(right, -left),
        np.max(np.abs(offsets @ basis[1]) / depth) / max(top, -bottom),
    )
    assert filled == pytest.approx(0.95, abs=1e-6)
