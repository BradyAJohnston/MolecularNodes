"""1UBQ electron density from PDBe, with an animated contour and a moving slice.

After ProteinMotion's ``examples/density_maps.py``. The map is the PDBe
``1ubq.ccp4`` (a full unit cell), loaded through Molecular Nodes' density
entity and styled with ``Density Style ISO Surface``, whose ``threshold`` the
timeline keys. The slice is a thin box (an empty) read by a ``Select Cube``
node: a ``Delete Geometry`` after the surface keeps only what is inside it, and
the timeline moves the box through the cell.
"""

import urllib.request
import bpy
import numpy as np
from _common import GOLD, make_canvas, render, rgba, show, title
from nodebpy import geometry as g
import molecularnodes as mn
from molecularnodes.blender import utils
from molecularnodes.entities.density import Grids
from molecularnodes.nodes import geometry as mg

MAP_URL = "https://www.ebi.ac.uk/pdbe/coordinates/files/1ubq.ccp4"

SHELL = (0.8, 0.8, 0.8, 1.0)

canvas = make_canvas()
map_path = mn.download.CACHE_DIR / "1ubq.ccp4"
if not map_path.exists():
    map_path.parent.mkdir(parents=True, exist_ok=True)
    urllib.request.urlretrieve(MAP_URL, map_path)

mol = mn.Molecule.fetch("1UBQ", hide="water")
mat = mn.material.Default().material
# PM: protein.set_residue_opacity(0.08); helix.set_opacity(1). The Default
# material reads the Color attribute's alpha, so colour the context faint.
mol.set_color(rgba("#9fb3c8", alpha=0.08), "protein")
mol.set_color(rgba(GOLD), "resid 23-34")

with mol.tree.reset() as (atoms, join):
    sticks = mg.StyleBallAndStick(atoms, material=mat)
    sticks >> join


density = Grids.load(map_path, style=None)
# PM contours in sigma of the original map; the node's threshold is in map
# units, so convert from the grid's statistics
values = density.grid.grid
sigma = lambda n: float(values.mean() + n * values.std())  # noqa: E731

# only the part of the surface inside the box empty is kept: scaling and moving
# the box cuts a section
box = bpy.data.objects.new("slice", None)
box.empty_display_type = "CUBE"
bpy.context.scene.collection.objects.link(box)

with density.tree.reset() as (volume, join):
    shell = mg.DensityStyleISOSurface(
        volume,
        threshold=sigma(1.5),
        positive=SHELL,
        negative=SHELL,
        material=mat,
    )
    outside = mg.SelectCube(object=box).o.inverted
    shell >> g.DeleteGeometry.point(selection=outside) >> join

# start with the box around the whole surface; a cube empty spans -1 to 1, so
# its scale is half the box
box.scale = (1000, 1000, 1000)
points = utils.evaluated_points(density.object)
low, high = points.min(axis=0), points.max(axis=0)
box.location = tuple((low + high) / 2)
full = tuple((high - low) / 2 * 1.05)
box.scale = full
# PM: density.crop(helix, padding=2.5) - no crop yet, the whole cell is shown.

helix = mol.get_view("resid 23-34")
canvas.look_at(helix, viewpoint=(70, 0, 25), margin=0.55)
heading = title(mol, "Electron density", size=42)
detail = title(mol, "1UBQ · helix 23–34 · PDBe map", position=(0.06, 0.13), size=25)

z_low = box.location.z - full[2]
z_span = 2 * full[2]
with canvas.timeline() as t:
    t.set_visible(shell, False)
    show(t, heading, detail)
    # PM: FadeIn(shell)
    t.play(
        [
            t.fade(shell, 1.0),
            t.tween(shell.i.threshold, sigma(2.5)),
            canvas.camera.orbit(14),
        ],
        2,
    )
    t.play(t.tween(shell.i.threshold, sigma(1.5)), 1.5)
    # PM: local.slice("z", 0.15, ...) then section.animate.set_slice(0.85)
    centre = np.array(box.location)
    t.set((box, "scale"), (full[0], full[1], 0.03 * full[2]))
    t.set((box, "location"), (centre[0], centre[1], z_low + 0.15 * z_span))
    t.play(
        t.tween((box, "location"), (centre[0], centre[1], z_low + 0.85 * z_span)),
        3,
    )
    t.set((box, "scale"), full)
    t.wait(0.5)

render(canvas, t, "density_maps")
