"""Small scenes, one per documentation snippet.

After ProteinMotion's ``examples/docs_examples.py``. Run all of them, or one:

    uv run python docs/examples/timeline/scripts/docs_examples.py out_dir [name]

Scenes whose subject Molecular Nodes cannot animate yet (write-on text, 3D
highlights, charge contacts, deformation) render what can be shown and say
what is missing in a comment.
"""

import sys
from _common import (
    CYAN,
    GOLD,
    align_frames,
    callout,
    design_pixels,
    make_canvas,
    render,
    rgba,
    show,
    spin,
    switch,
    title,
)
import molecularnodes as mn
from molecularnodes.nodes import geometry as mg

SCENES = {}


def scene(fn):
    SCENES[fn.__name__] = fn
    return fn


def ubiquitin(canvas, style="cartoon", viewpoint=(70, 0, 37), margin=0.05, **kwargs):
    mol = mn.Molecule.fetch("1UBQ")
    mol.add_style(style, selection="protein", **kwargs)
    canvas.look_at(mol, viewpoint=viewpoint, margin=margin)
    return mol


@scene
def motion(canvas):
    mol = mn.Molecule.fetch("1UBQ", hide="water")
    mat = mn.material.Default().material
    with mol.tree.reset() as (atoms, join):
        cartoon = mg.StyleCartoon(atoms, material=mat)
        ribbon = mg.StyleRibbon(atoms, material=mat)

        for x in (cartoon, ribbon):
            x >> join

    canvas.look_at(mol, viewpoint=(70, 0, 37), margin=0.05)
    with canvas.timeline() as t:
        t.set_visible(mol, False)
        t.play(t.fade(cartoon, 1.0), 0.8)  # PM: FadeIn(p)
        t.play(spin(mol, 180), 3)
        switch(t, [cartoon, ribbon], [ribbon])
        t.play(
            [t.tween((mol.object, "location"), (0.5, 0, 0)), canvas.camera.orbit(34)],
            2,
        )
        t.wait(0.5)
    return t


@scene
def representations(canvas):
    mol = mn.Molecule.fetch("1UBQ", hide="water")
    mat = mn.material.Default().material
    with mol.tree.reset() as (atoms, join):
        styles = [
            mg.StyleCartoon(atoms, material=mat),
            mg.StyleRibbon(atoms, material=mat),
            mg.StyleBallAndStick(atoms, material=mat),
            mg.StyleSurface(atoms, material=mat),
        ]
        for x in styles:
            x >> join

    canvas.look_at(mol, viewpoint=(70, 0, 37), margin=0.05)
    with canvas.timeline() as t:
        t.set_visible(styles[1:], False)
        t.wait(1)
        for style in styles[1:]:
            switch(t, styles, [style])
            t.play(spin(mol, 26), 1.5)
    return t


@scene
def region_focus(canvas):
    mol = ubiquitin(canvas)
    mol.set_color(GOLD, "resid 23-34")  # PM: helix.highlight(style="box")
    helix = mol.get_view("resid 23-34")
    with canvas.timeline() as t:
        t.play(canvas.camera.look_at(helix, margin=0.3), 1.5)
        t.play(canvas.camera.orbit(23), 2)
        t.play(canvas.camera.look_at(mol, margin=0.05), 1.5)
    return t


@scene
def highlights(canvas):
    # PM: helix.highlight(style="sphere" | "box" | "atoms") - the planned Style
    # Highlight node. The helix is coloured and shown with each representation.
    mol = ubiquitin(canvas)
    mol.set_color(GOLD, "resid 23-34")
    with canvas.timeline() as t:
        t.play(spin(mol, 40), 3)
    return t


@scene
def writing(canvas):
    # PM: Write(title, lag_ratio=0.12) / Unwrite(title) - vector write-on needs a
    # ``progress`` property on text annotations; the title is cut in and out.
    mol = ubiquitin(canvas)
    heading = title(mol, "Protein motion", position=(0.1, 0.38), size=130)
    with canvas.timeline() as t:
        show(t, heading)
        t.wait(2.5)
        t.wait(1)
        show(t, heading, visible=False)
        t.wait(0.5)
    return t


@scene
def text_placement(canvas):
    mol = ubiquitin(canvas)
    heading = title(
        mol, "α helix / β sheet", position=(0.06, 0.08), size=80, color=CYAN
    )
    footer = title(mol, "PDB 1UBQ", position=(0.8, 0.9), size=40)
    with canvas.timeline() as t:
        show(t, heading, footer)
        t.wait(1)
        t.play(t.tween((heading, "location"), (0.10, 0.65)), 1)
        # PM: title.animate.set_opacity(0.4) - labels have no opacity; shrink instead
        t.play(t.tween((heading, "text_size"), design_pixels(50)), 0.5)
        t.wait(1)
    return t


@scene
def callout_scene(canvas):
    mol = ubiquitin(canvas, margin=0.05)
    note = callout(
        mol,
        "resid 23-34 and name CA",
        "α helix|Residues 23–34",
        offset=(-260, 40),
        size=48,
    )
    mol.set_color(GOLD, "resid 23-34")  # PM: helix.highlight(style="box")
    with canvas.timeline() as t:
        show(t, note)
        t.wait(1)
        t.play(canvas.camera.orbit(29), 3)
        t.wait(1)
    return t


@scene
def residue_labels(canvas):
    mol = ubiquitin(canvas, margin=0.05)
    labels = []
    for resid, offset in ((8, (-270, -90)), (44, (440, -100)), (70, (380, 150))):
        residue = mol.universe.select_atoms(f"resid {resid} and name CA").residues[0]
        labels.append(
            callout(
                mol,
                f"resid {resid} and name CA",
                f"{residue.resname.title()} {resid}",
                offset=offset,
                size=40,
            )
        )
    with canvas.timeline() as t:
        show(t, *labels)
        t.wait(1)
        t.play(canvas.camera.orbit(20), 2)
        t.wait(1)
    return t


@scene
def residue_colors(canvas):
    mol = mn.Molecule.fetch("1UBQ")
    mol.set_color(CYAN, "resid 23-34")
    mol.set_color(GOLD, "resid 2-7")
    # opacity through the Color alpha, which the Default material reads
    mol.set_color(rgba("#9fb3c8", alpha=0.2), "resid 71-76")
    mol.add_style("cartoon", selection="protein")
    canvas.look_at(mol, viewpoint=(70, 0, 37), margin=0.05)
    with canvas.timeline() as t:
        t.play(spin(mol, 40), 3)
    return t


@scene
def color_change(canvas):
    # PM: Colorize(helix, cyan, residue_delay=0.09); the colour blends in
    # without the per-residue stagger
    mol = mn.Molecule.fetch("1UBQ")
    mol.add_style("cartoon", selection="protein")
    canvas.look_at(mol, viewpoint=(70, 0, 37), margin=0.05)
    with canvas.timeline() as t:
        t.wait(1)
        t.play(
            [
                t.recolor(mol, CYAN, selection="resid 23-34"),
                t.recolor(mol, GOLD, selection="resid 2-7"),
            ],
            1.5,
        )
        t.wait(1)
    return t


@scene
def opacity(canvas):
    mol = mn.Molecule.fetch("1UBQ", hide="water")
    mat = mn.material.Default().material
    mol.set_color(CYAN, "resid 23-34")
    with mol.tree.reset() as (atoms, join):
        in_helix = mg.SelectResIDRange(min=23, max=34)
        helix = mg.StyleBallAndStick(
            atoms, selection=in_helix.o.selection, material=mat
        )
        context = mg.StyleBallAndStick(
            atoms, selection=in_helix.o.inverted, material=mat
        )

        for x in (helix, context):
            x >> join

    canvas.look_at(mol, viewpoint=(70, 0, 37), margin=0.05)
    with canvas.timeline() as t:
        t.wait(0.5)
        t.play(t.fade(helix, 0.1), 2)  # SetOpacity(helix, 0.1)
        t.wait(0.7)
        t.play(t.fade(helix, 1.0), 1.5)
        t.wait(0.5)
    return t


@scene
def surface(canvas):
    mol = ubiquitin(canvas, style="surface")
    with canvas.timeline() as t:
        t.play(spin(mol, 46), 3)
    return t


@scene
def distances(canvas):
    mol = ubiquitin(canvas, style="ball_and_stick", margin=0.1)
    ruler = mol.annotations.add_com_distance(
        selection1="resid 23 and name CA",
        selection2="resid 34 and name CA",
        text1="Cα 23",
        text2="Cα 34",
    )
    ruler.visible = False
    heading = title(mol, "Distance", size=48)
    with canvas.timeline() as t:
        show(t, ruler, heading)
        t.wait(1.5)
        t.play(canvas.camera.orbit(20), 2)
        show(t, ruler, heading, visible=False)
        t.wait(0.5)
    return t


@scene
def hydrogen_bonds(canvas):
    # PM: HydrogenBonds(p, donors=..., max_distance=3.5, min_angle=150).highlight()
    # MDAnalysis needs explicit hydrogens, so this is the 2K39 NMR model of
    # ubiquitin rather than the 1UBQ crystal structure
    mol = mn.Molecule.fetch("2K39")
    mat = mn.material.Default().material
    hbonds = mol.calculations.hbonds(
        selection="protein", d_a_cutoff=3.5, d_h_a_angle_cutoff=150
    )
    with mol.tree.reset() as (atoms, join):
        cartoon = mg.StyleCartoon(atoms, material=mat)
        network = mg.StyleHBonds(
            atoms,
            data_object=hbonds.object,
            radius=0.2,
            color=rgba(GOLD),
            material=mat,
        )

        for x in (cartoon, network):
            x >> join

    canvas.look_at(mol, viewpoint=(70, 0, 37), margin=0.1)
    with canvas.timeline() as t:
        t.set_visible(network, False)
        t.wait(0.5)
        t.play(t.fade(network, 1.0), 1)
        t.wait(0.5)
        t.play(canvas.camera.orbit(34), 3)
        t.wait(1)
    return t


@scene
def charge_contacts(canvas):
    # PM: Electrostatics(p, charges="formal", ...).highlight(mode="2d") needs the
    # planned Coulomb Contacts node. Nothing to animate yet; a still turntable.
    ubiquitin(canvas, style="ball_and_stick")
    with canvas.timeline() as t:
        t.play(canvas.camera.orbit(29), 3)
        t.wait(1)
    return t


@scene
def deformation(canvas):
    # PM: Deform(p, stretch) then Morph(p, rest) needs the planned Morph To
    # Attribute node. Scaling the object stands in for the stretch.
    mol = ubiquitin(canvas, margin=0.05)
    with canvas.timeline() as t:
        t.play(t.tween((mol.object, "scale"), (1.4, 1, 1)), 2)
        t.wait(0.5)
        t.play(t.tween((mol.object, "scale"), (1, 1, 1)), 2)
        t.wait(0.5)
    return t


@scene
def nmr_states(canvas):
    mol = mn.Molecule.fetch("2K39")
    align_frames(mol, "name CA and resid 1-70")
    mol.add_style("cartoon", selection="protein")
    canvas.look_at(mol, viewpoint=(70, 0, 37), margin=0.05)
    with canvas.timeline() as t:
        t.play(mol.play(0, 2), 6, easing="smooth")
        t.wait(0.5)
    return t


if __name__ == "__main__":
    names = sys.argv[2:] or list(SCENES)
    for name in names:
        canvas = make_canvas()
        canvas.clear()
        t = SCENES[name](canvas)
        render(canvas, t, f"docs_{name}")
