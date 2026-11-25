"""Ubiquitin NMR conformers (2K39): playback with camera focus on regions.

After ProteinMotion's ``examples/nmr_regions.py``. The 3D region highlights
(sphere, box, atom halos) have no style node yet; the regions are coloured.
"""

from _common import CYAN, GOLD, align_frames, make_canvas, render, switch
import molecularnodes as mn
from molecularnodes.nodes import geometry as mg

canvas = make_canvas()
mol = mn.Molecule.fetch("2K39")
mat = mn.material.Default().material
align_frames(mol, "name CA and resid 1-70")
mol.set_color(GOLD, "resid 23-34")
mol.set_color(CYAN, "resid 71-76")

with mol.tree.reset() as (atoms, join):
    cartoon = mg.StyleCartoon(atoms, material=mat)
    sticks = mg.StyleBallAndStick(atoms, material=mat)

    for x in (cartoon, sticks):
        x >> join

helix = mol.get_view("resid 23-34")
tail = mol.get_view("resid 71-76")
canvas.look_at(mol, viewpoint=(70, 0, 40), margin=0.15)

with canvas.timeline() as t:
    t.set_visible(sticks, False)
    t.wait(0.5)
    # PM: PlayTrajectory(p, start=0, end=20, state_easing=smooth). The entity
    # interpolates between models when its `interpolate` property is on.
    t.play(mol.play(0, 20), 4, easing="smooth")
    # PM: FadeIn(sphere), FadeIn(box) around the helix
    t.play(canvas.camera.look_at(helix, margin=0.3), 1.8)
    t.play(mol.play(20, 35), 4.5, easing="smooth")
    t.play(canvas.camera.look_at(mol, margin=0.15), 1.8)
    # PM: FadeIn(halo), FadeIn(tail_box) around the tail
    t.play(canvas.camera.look_at(tail, margin=0.3), 1.8)
    switch(t, [cartoon, sticks], [sticks])
    t.play(mol.play(35, 45), 5, easing="smooth")
    t.play(canvas.camera.look_at(mol, margin=0.15), 1.8)
    t.wait(0.5)

render(canvas, t, "nmr_regions")
