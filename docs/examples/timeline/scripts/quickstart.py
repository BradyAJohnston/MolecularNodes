"""A first film: a turn, a live region highlight, focus, and ball-and-stick.

After ProteinMotion's ``examples/quickstart.py`` (ubiquitin, 1UBQ).
"""

from _common import GOLD, make_canvas, render, switch
import molecularnodes as mn
from molecularnodes.nodes import geometry as mg

canvas = make_canvas()
mol = mn.Molecule.fetch("1UBQ", hide="water")
mat = mn.material.Default().material
mol.set_color(GOLD, "resid 23-34")

with mol.tree.reset() as (atoms, join):
    cartoon = mg.StyleCartoon(atoms, material=mat)
    sticks = mg.StyleBallAndStick(atoms, material=mat)

    for x in (cartoon, sticks):
        x >> join

helix = mol.get_view("resid 23-34")
canvas.look_at(mol, viewpoint=(70, 0, 20), margin=0.1)

with canvas.timeline() as t:
    t.set_visible(mol, False)
    # PM: FadeIn(protein) while the camera turns
    t.play([t.fade(cartoon, 1.0), canvas.camera.orbit(70)], 2)
    # PM: helix.highlight(style="box") - no highlight style yet, the helix is
    # coloured gold above instead.
    t.play(canvas.camera.look_at(helix, margin=0.3), 1.5)
    t.play(canvas.camera.orbit(30), 1.5)
    t.play(canvas.camera.look_at(mol, margin=0.1), 1.2)
    switch(t, [cartoon, sticks], [sticks])
    t.wait(0.8)

render(canvas, t, "quickstart")
