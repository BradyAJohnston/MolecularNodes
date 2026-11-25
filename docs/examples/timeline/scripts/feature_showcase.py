"""A continuous calmodulin feature tour, with no scene cuts.

After ProteinMotion's ``examples/feature_showcase.py``. Chapters that need a
node Molecular Nodes does not have yet (the contact-guided morph into troponin
C, hydrogen bonds, electrostatics, write-on text) are marked in comments; the
NMR playback uses the deposited 1CFC ensemble directly rather than a mapped
XTC.
"""

from _common import (
    BLUE,
    GOLD,
    TEAL,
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

MUTED = "#9eafc4"

canvas = make_canvas()
mol = mn.Molecule.fetch("1CLL", hide="not protein")
mat = mn.material.Default().material
helix, lobe = "protein and resid 69-88", "protein and resid 5-38"
mol.set_color("#8299ad")

with mol.tree.reset() as (atoms, join):
    # the regions and their context are separate styles, so the context can be faded
    regions = mg.SelectResIDRange(min=69, max=88)
    regions = mg.SelectResIDRange(or_=regions, min=5, max=38)
    cartoon = mg.StyleCartoon(atoms, selection=regions.o.selection, material=mat)
    cartoon_ctx = mg.StyleCartoon(atoms, selection=regions.o.inverted, material=mat)
    ribbon = mg.StyleRibbon(atoms, material=mat)
    sticks = mg.StyleBallAndStick(atoms, material=mat)
    surface = mg.StyleSurface(atoms, material=mat)

    for x in (cartoon, cartoon_ctx, ribbon, sticks, surface):
        x >> join

styles = [cartoon, cartoon_ctx, ribbon, sticks, surface]
canvas.look_at(mol, viewpoint=(72, 0, 12), margin=0.35)

chapters = {}
for n, (name, head, detail) in enumerate(
    [
        (
            "Representations",
            "One protein. Every view.",
            "Cartoon · ribbon · ball and stick · surface",
        ),
        (
            "Color + transparency",
            "Color flows through residues.",
            "One selection across every representation",
        ),
        (
            "Focus + annotation",
            "Stay with the same structure.",
            "Eased focus · callouts",
        ),
        (
            "States",
            "Calmodulin keeps moving.",
            "1CFC NMR conformers · illustrative interpolation, not MD",
        ),
        (
            "One continuous scene",
            "Every detail. One connected story.",
            "Authored in Python · rendered in Blender",
        ),
    ],
    start=1,
):
    chapters[name] = (
        title(
            mol,
            f"{n:02d} / {name.upper()}",
            position=(0.06, 0.055),
            size=24,
            color=TEAL,
        ),
        title(mol, head, position=(0.06, 0.103), size=62),
        title(mol, detail, position=(0.06, 0.925), size=23, color=MUTED),
    )
identity = title(mol, "CALMODULIN · 1CLL", position=(0.72, 0.055), size=23, color=MUTED)
badges = {
    name: title(mol, name, position=(0.72, 0.83), size=34, color=color)
    for name, color in (
        ("Cartoon", TEAL),
        ("Ribbon", BLUE),
        ("Ball and stick", GOLD),
        ("Molecular surface", TEAL),
    )
}
note = callout(
    mol,
    helix,
    "Central helix|Calmodulin · residues 69–88",
    offset=(-260, 40),
    size=38,
    color=TEAL,
)
current = None


def heading(t, name):
    global current
    if current:
        show(t, *chapters[current], visible=False)
    show(t, *chapters[name])
    current = name


with canvas.timeline() as t:
    t.set_visible([ribbon, sticks, surface], False)
    heading(t, "Representations")
    show(t, identity, badges["Cartoon"])
    t.play(canvas.camera.orbit(7), 1.8)
    last = badges["Cartoon"]
    for style, name in (
        (ribbon, "Ribbon"),
        (sticks, "Ball and stick"),
        (surface, "Molecular surface"),
    ):
        show(t, last, visible=False)
        switch(t, styles, [style])
        show(t, badges[name])
        t.play(canvas.camera.orbit(7), 1.9)
        t.play(canvas.camera.orbit(5), 1.1)
        last = badges[name]
    show(t, last, visible=False)
    switch(t, styles, [cartoon, cartoon_ctx])

    heading(t, "Color + transparency")
    # PM: Colorize(helix, TEAL, residue_delay=0.065), Colorize(lobe, GOLD, ...);
    # the colour blends in without the per-residue stagger
    recolored = [cartoon, ribbon, sticks, surface]
    t.play(
        [
            t.recolor(recolored, TEAL, selection=helix),
            t.recolor(recolored, GOLD, selection=lobe),
            canvas.camera.orbit(7),
        ],
        2.5,
    )
    t.play([t.fade(cartoon_ctx, 0.2), canvas.camera.orbit(6)], 2)
    t.play([t.fade(cartoon_ctx, 1.0), canvas.camera.orbit(5)], 1.5)

    heading(t, "Focus + annotation")
    # PM: helix.highlight(style="sphere"), highlight(style="box") - no highlight style yet
    t.play(
        [
            canvas.camera.look_at(mol.get_view(helix), margin=0.3),
            t.fade(cartoon_ctx, 0.05),
        ],
        2.8,
    )
    show(t, note)
    t.play(canvas.camera.orbit(13), 2.6)
    show(t, note, visible=False)
    t.play(
        [canvas.camera.look_at(mol, margin=0.35), t.fade(cartoon_ctx, 1.0)],
        2.5,
    )

    heading(t, "States")
    # PM plays a 1CFC ensemble mapped onto 1CLL's atoms, then Deform + Morph.
    # Here the deposited ensemble is a second entity, cut in at this point.
    t.wait(0.5)

render(canvas, t, "feature_showcase_a")

nmr = mn.Molecule.fetch("1CFC")
align_frames(nmr, "name CA")
nmr.set_color("#8299ad")
nmr.add_style("cartoon", selection="protein")
mol.object.hide_render = True
canvas.look_at(nmr, viewpoint=(72, 0, 12), margin=0.35)
nmr_identity = title(
    nmr, "CALMODULIN · 1CFC", position=(0.72, 0.055), size=23, color=MUTED
)
with canvas.timeline(start=t.frame_end + 1) as t2:
    show(t2, nmr_identity)
    t2.play(
        [nmr.play(0, nmr.universe.trajectory.n_frames - 1), canvas.camera.orbit(14)],
        7,
    )
    # PM: BackboneMorph(p, troponin, match=...) - planned Morph To Attribute node;
    # HydrogenBonds, Distance, Electrostatics - planned analysis nodes
    t2.play(canvas.camera.orbit(10), 2)
    t2.wait(1)

render(canvas, t2, "feature_showcase_b")
