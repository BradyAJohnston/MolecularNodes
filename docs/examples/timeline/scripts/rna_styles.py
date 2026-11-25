"""Yeast tRNA: base shapes, a loop callout, B-factor colours and a surface.

After ProteinMotion's ``examples/rna_styles.py`` (1EHZ).
"""

from _common import GOLD, callout, make_canvas, render, show, switch, title
import molecularnodes as mn
from molecularnodes.nodes import geometry as mg

canvas = make_canvas()
mol = mn.Molecule.fetch("1EHZ", hide="not nucleic")
mat = mn.material.Default().material
loop = "nucleic and resid 32-38"
# PM's BaseStyle "rings" / "slabs" are the cartoon's base shapes; each is a
# style node here and the timeline cross-fades between them

with mol.tree.reset() as (atoms, join):
    in_loop = mg.SelectResIDRange(min=32, max=38)
    color = mg.ColorMatplotlib(mg.FieldRemap(mg.BFactor()), uniform="plasma")
    by_bfactor_atoms = mg.SetColor(atoms, color=color).o.atoms

    slabs = mg.StyleCartoon(
        atoms, selection=in_loop.o.selection, base_shape="Rectangle", material=mat
    )
    faint = mg.StyleCartoon(
        atoms, selection=in_loop.o.inverted, base_shape="Rectangle", material=mat
    )
    rings = mg.StyleCartoon(atoms, base_shape="Cylinder", material=mat)
    by_bfactor = mg.StyleCartoon(by_bfactor_atoms, material=mat)
    surface = mg.StyleSurface(by_bfactor_atoms, material=mat)

    for x in (slabs, faint, rings, by_bfactor, surface):
        x >> join

canvas.look_at(mol, viewpoint=(70, 0, -30), margin=0.2)
heading = title(mol, "Transfer RNA · 1EHZ", position=(0.055, 0.10), size=30)
note = callout(mol, loop, "Anticodon loop|Residues 32–38", offset=(200, -60), size=34)
# PM: ColorLegend(scale, title="Deposited B factor") - no legend annotation yet.

with canvas.timeline() as t:
    t.set_visible([rings, by_bfactor, surface], False)
    t.play(canvas.camera.focus(mol.get_view(loop), fstop=0.2), 0)
    show(t, heading)
    t.play(canvas.camera.orbit(20), 3)
    # PM: Colorize(loop, gold, residue_delay=0.08), SetOpacity(context, 0.18)
    t.play(
        [
            t.recolor(slabs, GOLD),
            t.recolor(rings, GOLD, selection=loop),
            t.fade(faint, 0.18),
        ],
        1.5,
    )
    show(t, note)
    t.play(canvas.camera.orbit(9), 1.5)
    # PM: BaseStyle(rna, "slabs") -> here base rings fade in over the slabs,
    # showing every residue with the same style again
    t.play(t.fade(rings, 1.0), 0.5)
    t.play(canvas.camera.orbit(9), 1.5)
    show(t, note, visible=False)
    t.play(t.fade(faint, 1.0), 1)
    switch(t, [slabs, faint, rings, by_bfactor, surface], [by_bfactor])
    t.wait(1.5)
    switch(t, [slabs, faint, rings, by_bfactor, surface], [surface])
    t.play(canvas.camera.orbit(9), 1.5)
    t.play(canvas.camera.orbit(17), 2.5)
    t.wait(0.5)

render(canvas, t, "rna_styles")
