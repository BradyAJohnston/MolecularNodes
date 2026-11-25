"""B-DNA (1BNA) to Z-DNA (2DCG), chain A.

After ProteinMotion's ``examples/dna_morph.py``. The C1' contact-guided morph
needs the planned ``Morph To Attribute`` node; the two structures are
cross-faded instead.
"""

from _common import make_canvas, render, show, spin, title
import molecularnodes as mn
from molecularnodes.nodes import geometry as mg

canvas = make_canvas()
source = mn.Molecule.fetch("1BNA")
target = mn.Molecule.fetch("2DCG", hide="not nucleic")
mat = mn.material.Default().material
source.set_color("#75b8d9", "nucleic")
target.set_color("#df92a0", "nucleic")

with source.tree.reset() as (atoms, join):
    in_chain = mg.ChainID().o.chain_id == 0
    cartoon = mg.StyleCartoon(
        atoms, selection=in_chain, base_shape="Cylinder", material=mat
    )
    cartoon >> join

with target.tree.reset() as (atoms, join):
    in_chain = mg.ChainID().o.chain_id == 0
    cartoon = mg.StyleCartoon(
        atoms, selection=in_chain, base_shape="Cylinder", material=mat
    )
    sticks = mg.StyleBallAndStick(atoms, selection=in_chain, material=mat)

    for x in (cartoon, sticks):
        x >> join

canvas.look_at(source, viewpoint=(75, 0, -15), margin=0.05)
caption = title(source, "1BNA A → 2DCG A", position=(0.055, 0.89), size=27)
heading = title(source, "DNA morph · C1′ anchors", position=(0.055, 0.10), size=40)

with canvas.timeline() as t:
    t.set_visible(target, False)
    show(t, caption, heading)
    t.wait(1)
    # PM: BackboneMorph(source, target, match=match, residue_delay=0.25, run_time=5)
    t.play(spin(source, 60), 2.5)
    t.play(
        [
            t.fade(source, 0.0),
            t.fade(cartoon, 1.0),
            canvas.camera.look_at(target.get_view("chainID A"), margin=0.2),
        ],
        1.5,
    )
    t.play(t.fade(sticks, 1.0), 0.5)
    t.play(canvas.camera.orbit(20), 2)
    t.wait(0.5)

render(canvas, t, "dna_morph")
