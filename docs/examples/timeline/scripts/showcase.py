"""Ubiquitin: representations, a camera sweep and a synthetic trajectory.

After ProteinMotion's ``examples/showcase.py``. The animated motion is
synthetic (a sine-wave displacement), not an MD simulation; it is built as an
in-memory MDAnalysis trajectory so the entity plays it like any other.
"""

import MDAnalysis as mda
import numpy as np
from _common import make_canvas, render, spin, switch, world_points
from MDAnalysis.coordinates.memory import MemoryReader
import molecularnodes as mn
from molecularnodes.nodes import geometry as mg


def synthetic_motion(xyz, phase):
    centered = xyz - xyz.mean(0)
    x, y, z = centered.T
    displacement = np.column_stack(
        (
            1.6 * np.sin(y * 0.12 + phase),
            0.9 * np.sin(z * 0.13 + phase),
            1.6 * np.sin(x * 0.10 + phase),
        )
    )
    return xyz + displacement


canvas = make_canvas()
pdb = mn.download.StructureDownloader().download("1UBQ", format="pdb")
u = mda.Universe(pdb)
original = u.atoms.positions.copy()
frames = [synthetic_motion(original, phase) for phase in np.linspace(0, 2 * np.pi, 61)]
u.load_new(np.stack(frames), format=MemoryReader)
mol = mn.Molecule(u)
mol.hide("not protein")
mat = mn.material.Default().material

with mol.tree.reset() as (atoms, join):
    cartoon = mg.StyleCartoon(atoms, material=mat)
    ribbon = mg.StyleRibbon(atoms, material=mat)
    sticks = mg.StyleBallAndStick(atoms, material=mat)

    for x in (cartoon, ribbon, sticks):
        x >> join

canvas.look_at(mol, viewpoint=(75, 0, -20), margin=0.05)

with canvas.timeline() as t:
    t.set_visible(mol, False)
    # PM: FadeIn(p)
    t.play(t.fade(cartoon, 1.0), 0.8)
    t.play(spin(mol, 126), 3.2)
    switch(t, [cartoon, ribbon, sticks], [ribbon])
    t.play(spin(mol, 50, axis="x"), 2)
    switch(t, [cartoon, ribbon, sticks], [sticks])
    t.play(canvas.camera.orbit(50), 2)
    switch(t, [cartoon, ribbon, sticks], [cartoon])
    # PM: Deform(p, stretch) then Morph(p, original) - needs Morph To Attribute
    t.play([mol.play(0, 60), spin(mol, 85)], 4, easing="linear")
    t.wait(0.7)

render(canvas, t, "showcase")

# Gallery: three copies side by side, each spinning
canvas.clear()
copies = []
for offset, style in ((-3.6, "cartoon"), (0.0, "ribbon"), (3.6, "ball_and_stick")):
    mol = mn.Molecule.fetch("1UBQ")
    mol.add_style(style)
    mol.object.location = (offset, 0.0, 0.0)
    copies.append(mol)
canvas.look_at(world_points(*copies), viewpoint="front", margin=0.1)
with canvas.timeline() as t:
    t.play((spin(mol, 360) for mol in copies), 12, easing="linear")

render(canvas, t, "showcase_gallery")
