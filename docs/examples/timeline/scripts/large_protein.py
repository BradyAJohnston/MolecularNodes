"""Actual GroEL/GroES coordinates: 21 chains, coloured by chain.

After ProteinMotion's ``examples/large_protein.py``.
"""

from _common import make_canvas, render, spin, switch
import molecularnodes as mn
from molecularnodes.nodes import geometry as mg

canvas = make_canvas()
mol = mn.Molecule.fetch("1AON")
mat = mn.material.Default().material

with mol.tree.reset() as (atoms, join):
    atoms = mg.SetColor(atoms, color=mg.ColorAttributeRandom(name="chain_id")).o.atoms
    cartoon = mg.StyleCartoon(atoms, material=mat)
    sticks = mg.StyleBallAndStick(atoms, material=mat)

    for x in (cartoon, sticks):
        x >> join

canvas.look_at(mol, viewpoint=(80, 0, 17), margin=0.05)
# PM: camera.depth_cue = 0.45 - no depth cue (mist) shortcut yet.

with canvas.timeline() as t:
    t.set_visible(sticks, False)
    t.wait(0.5)
    t.play(spin(mol, 180), 4, easing="linear")
    switch(t, [cartoon, sticks], [sticks])
    t.play(spin(mol, 90), 3, easing="linear")
    t.wait(0.5)

render(canvas, t, "large_protein_complex")

# a single subunit, on its own
canvas.clear()
subunit = mn.Molecule.fetch("1AON")
subunit.add_style("cartoon", selection="chainID A")
canvas.look_at(subunit, viewpoint=(80, 0, 17), margin=0.05)
with canvas.timeline() as t:
    t.play(spin(subunit, 360), 6, easing="linear")

render(canvas, t, "large_protein_subunit")
