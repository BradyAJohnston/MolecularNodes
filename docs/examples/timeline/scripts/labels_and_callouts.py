"""Titles, live region callouts and residue labels on the 2K39 NMR ensemble.

After ProteinMotion's ``examples/labels_and_callouts.py``. Write / Unwrite
(vector write-on) needs a ``progress`` property on text annotations; labels
are cut in and out here.
"""

from _common import (
    CYAN,
    GOLD,
    align_frames,
    callout,
    make_canvas,
    render,
    show,
    switch,
    title,
)
import molecularnodes as mn
from molecularnodes.nodes import geometry as mg

canvas = make_canvas()
mol = mn.Molecule.fetch("2K39")
mat = mn.material.Default().material
align_frames(mol, "name CA and resid 1-70")

with mol.tree.reset() as (atoms, join):
    cartoon = mg.StyleCartoon(atoms, material=mat)
    sticks = mg.StyleBallAndStick(atoms, material=mat)

    for x in (cartoon, sticks):
        x >> join

canvas.look_at(mol, viewpoint=(70, 0, 37), margin=0.15)

heading = title(mol, "Every residue has a story.", position=(0.065, 0.07), size=64)
subtitle = title(
    mol,
    "Ubiquitin · PDB 2K39 · 116 NMR conformers",
    position=(0.067, 0.15),
    size=26,
    color="#a3b3c7",
)
footer = title(
    mol,
    "Interpolated NMR conformers · model order is not physical time",
    position=(0.065, 0.93),
    size=21,
    color="#74869e",
)
helix_note = callout(
    mol,
    "resid 23-34 and name CA",
    "α helix|Residues 23–34",
    offset=(-260, 40),
    size=38,
    color=GOLD,
)
tail_note = callout(
    mol,
    "resid 71-76 and name CA",
    "C-terminal tail|Residues 71–76",
    offset=(220, -60),
    size=38,
    color=CYAN,
)
# residue labels at the Cα of residues 8, 44 and 70, ProteinMotion's label_residues
residue_labels = []
for resid, offset in ((8, (-270, -90)), (44, (520, -100)), (70, (400, 150))):
    residue = mol.universe.select_atoms(f"resid {resid} and name CA").residues[0]
    residue_labels.append(
        callout(
            mol,
            f"resid {resid} and name CA",
            f"{residue.resname.title()} {resid}",
            offset=offset,
            size=34,
        )
    )

with canvas.timeline() as t:
    t.set_visible(sticks, False)
    show(t, heading)  # PM: Write(title, stroke_width=1.8), run_time=2.2
    t.wait(2.2)
    show(t, subtitle, footer)
    t.wait(0.6)
    show(t, helix_note, tail_note)
    # PM: helix.highlight(style="sphere"), tail.highlight(style="atoms") - the
    # regions are recoloured instead
    t.play(
        [
            t.recolor(mol, GOLD, selection="resid 23-34"),
            t.recolor(mol, CYAN, selection="resid 71-76"),
        ],
        0.8,
    )
    t.wait(1.2)
    t.play([mol.play(0, 16), canvas.camera.orbit(20)], 4, easing="smooth")
    show(t, helix_note, tail_note, visible=False)
    t.wait(1.2)
    switch(t, [cartoon, sticks], [sticks])
    t.wait(0.3)
    show(t, *residue_labels)
    t.play(t.recolor(mol, GOLD, selection="resid 8 44 70"), 0.8)
    t.wait(1.2)
    t.play([mol.play(16, 36), canvas.camera.orbit(23)], 5, easing="smooth")
    t.wait(1)

render(canvas, t, "labels_and_callouts")
