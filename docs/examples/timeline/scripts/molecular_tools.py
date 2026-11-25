"""Residue styling, a surface, a live ruler, and the pieces that are not here yet.

After ProteinMotion's ``examples/molecular_tools.py`` (2K39). Electrostatic
contact rulers need the planned ``Coulomb Contacts`` node (hydrogen bonds are
in ``alpha_helix_hbonds.py``); the Cα distance ruler is the ``com_distance``
annotation, which follows the ensemble as it plays.
"""

from _common import (
    CYAN,
    GOLD,
    INK,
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
helix, strand = "resid 23-34", "resid 2-7"
mol.set_color("#8299ad")

with mol.tree.reset() as (atoms, join):
    # the regions and the rest are separate styles, so the rest can be faded
    regions = mg.SelectResIDRange(min=23, max=34)
    regions = mg.SelectResIDRange(or_=regions, min=2, max=7)
    cartoon = mg.StyleCartoon(atoms, selection=regions.o.selection, material=mat)
    faint = mg.StyleCartoon(atoms, selection=regions.o.inverted, material=mat)
    sticks = mg.StyleBallAndStick(atoms, material=mat)
    surface = mg.StyleSurface(atoms, material=mat)

    for x in (cartoon, faint, sticks, surface):
        x >> join

canvas.look_at(mol, viewpoint=(70, 0, 35), margin=0.25)

heading = title(mol, "Color is part of the story.", size=64)
note = title(
    mol,
    "Residue colors · local transparency",
    position=(0.065, 0.155),
    size=26,
    color=INK,
)
footer = title(
    mol,
    "Ubiquitin · 2K39 · interpolated conformers are not physical time",
    position=(0.065, 0.93),
    size=21,
    color="#74869e",
)
helix_note = callout(
    mol, helix, "α helix|Residues 23–34", offset=(-260, 40), size=36, color=CYAN
)
strand_note = callout(
    mol, strand, "β strand|Residues 2–7", offset=(220, -60), size=36, color=GOLD
)
ruler = mol.annotations.add_com_distance(
    selection1="resid 23 and name CA",
    selection2="resid 34 and name CA",
    text1="Cα 23",
    text2="Cα 34",
)
ruler.visible = False
surface_note = title(
    mol,
    "Surface · meshes follow the coordinates",
    position=(0.065, 0.155),
    size=26,
    color=INK,
)

with canvas.timeline() as t:
    t.set_visible([sticks, surface], False)
    show(t, heading, note, footer)
    # PM: Colorize(helix, CYAN, residue_delay=0.09), Colorize(strand, GOLD, ...);
    # the colour blends in without the per-residue stagger
    t.play(
        [
            t.recolor([cartoon, sticks, surface], CYAN, selection=helix),
            t.recolor([cartoon, sticks, surface], GOLD, selection=strand),
        ],
        2.5,
    )
    show(t, helix_note, strand_note)
    t.wait(1.2)
    t.play(t.fade(faint, 0.12), 1.3)  # SetOpacity(rest, 0.12)
    t.play(canvas.camera.orbit(20), 2)
    t.play(t.fade(faint, 1.0), 1)
    show(t, helix_note, strand_note, visible=False)
    switch(t, [cartoon, faint, sticks, surface], [sticks])
    show(t, ruler)
    t.wait(1.5)
    t.play(mol.play(0, 12), 3, easing="smooth")
    show(t, ruler, note, visible=False)
    switch(t, [cartoon, faint, sticks, surface], [surface])
    show(t, surface_note)
    t.play([mol.play(12, 24), canvas.camera.orbit(23)], 3, easing="smooth")
    t.play(canvas.camera.orbit(23), 2)
    t.wait(0.6)

render(canvas, t, "molecular_tools_styling")

# PM's second scene, InteractionsAndDistances: hydrogen-bond rulers with live
# donor-acceptor distances and screened electrostatic contacts. Hydrogen bonds
# are `mol.calculations.hbonds()` and the `Style HBonds` node (see
# alpha_helix_hbonds.py); electrostatic contacts need an analysis node that does
# not exist yet:
#
#   field = protein.measure.contacts(charges="formal", dielectric=80, screening_length=8)
#   t.play(field.show(mode="2d", max_pairs=3), run_time=1.6)
