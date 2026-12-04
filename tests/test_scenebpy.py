import shutil
import subprocess
import sys
from pathlib import Path
import molecularnodes as mn

# run with the package on its own on the path, so that importing anything from
# the rest of Molecular Nodes fails
SCRIPT = """
import sys
import bpy
import scenebpy

bpy.ops.wm.read_homefile(app_template="")
cube = bpy.data.objects["Cube"]


class Wrapper:
    object = cube


canvas = scenebpy.Canvas(
    scenebpy.Cycles(samples=1, device="CPU"),
    resolution=(32, 32),
    background=(1.0, 0.0, 0.0, 1.0),
)
assert "Cube" in bpy.data.objects
assert canvas.background == (1.0, 0.0, 0.0, 1.0)
canvas.compositor.device = "CPU"

canvas.camera.lens = 50
for viewpoint in ("front", "pca", "unobstructed", "raycast"):
    poses = []
    for target in (Wrapper(), cube):
        canvas.look_at(target, viewpoint=viewpoint, occluders=target)
        bpy.context.view_layer.update()
        poses.append(canvas.camera.camera.matrix_world.copy())
    assert poses[0] == poses[1]
assert canvas.pixel_size > 0

canvas.snapshot(sys.argv[1])
canvas.clear()
assert {obj.type for obj in canvas.scene.objects} == {"CAMERA", "LIGHT"}
assert not any("molecularnodes" in name for name in sys.modules)
"""


def test_standalone(tmp_path):
    package = Path(mn.__file__).parent / "scenebpy"
    shutil.copytree(package, tmp_path / "scenebpy")
    output = tmp_path / "snapshot.png"
    subprocess.run(
        [sys.executable, "-c", SCRIPT, str(output)],
        cwd=tmp_path,
        check=True,
    )
    assert output.stat().st_size > 0
