"""Calmodulin 1CLL: select a helix, fade its context, then pull lens focus.

After ProteinMotion's ``examples/eevee_focus.py``. Depth of field is Blender's
own, with the focus empty the timeline's ``focus`` clip places.
"""

from _common import BLUE, GOLD, callout, make_canvas, render, show, title
import molecularnodes as mn
from molecularnodes.nodes import geometry as mg

canvas = make_canvas()
mol = mn.Molecule.fetch("1CLL", hide="not protein")
mat = mn.material.Default().material
mol.set_color(BLUE)
mol.set_color(GOLD, "resid 5-19")
helix = "protein and resid 5-19"

with mol.tree.reset() as (atoms, join):
    # the helix and its context are separate styles, so the context can be faded
    in_helix = mg.SelectResIDRange(min=5, max=19)
    cartoon = mg.StyleCartoon(atoms, selection=in_helix.o.selection, material=mat)
    context = mg.StyleCartoon(atoms, selection=in_helix.o.inverted, material=mat)

    for x in (cartoon, context):
        x >> join

far_region = mol.get_view("resid 82-92 and name CA")
canvas.look_at(mol, viewpoint=(70, 0, 50), margin=0.12)
label = title(mol, "Calmodulin · 1CLL", position=(0.055, 0.1), size=30)
note = callout(
    mol, helix, "Alpha helix|Chain A · residues 5–19", offset=(220, -90), size=34
)

with canvas.timeline() as t:
    t.play(
        canvas.camera.focus(mol.get_view(f"{helix} and name CA"), fstop=0.06),
        0,
    )
    show(t, label, note)  # PM: Write(label) - no write-on yet
    # PM: SetOpacity(context, 0.06); the context is its own style, faded
    t.play(t.fade(context, 0.06), 1)
    t.play(canvas.camera.orbit(16), 2)
    t.wait(0.4)
    t.play(
        [canvas.camera.focus(far_region, fstop=0.04), t.fade(context, 0.35)],
        1.4,
    )
    t.wait(1.0)
    t.play(
        [
            canvas.camera.focus(mol.get_view(f"{helix} and name CA"), fstop=0.04),
            t.fade(context, 1.0),
        ],
        1.2,
    )
    t.wait(0.8)

render(canvas, t, "eevee_focus")
