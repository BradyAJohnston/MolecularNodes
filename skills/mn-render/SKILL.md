---
name: mn-render
description: How to render images and animations of molecules from a Python script with the molecularnodes package (Canvas, engines, framing, styles, materials, colour, trajectories, deterministic renders for tests). Load before writing or debugging any script that calls mn.Canvas, snapshot, animation or record.
---

# Rendering with Molecular Nodes from a Python script

## 1. Architecture and data model

Read this first: most of what follows comes from it.

- **A molecule is a mesh.** Each `mn.Molecule` is one Blender mesh object. Atoms are
  vertices and bonds are edges. Per-atom data (`position`, `Color`, `chain_id`,
  `res_id`, selections, ...) are named attributes on that mesh. Positions are Å times
  `world_scale = 0.1`, so 1 Å is 0.1 Blender units.
- **The universe is the source of truth.** Every molecule is bound to an
  `MDAnalysis.Universe` (`mol.universe`). Files read by biotite are converted into one
  as well. The mesh is a view of the universe: when the scene frame changes,
  `set_frame` moves the universe to the matching frame and writes positions and any
  updating selections or calculations back onto the mesh. Single-frame structures skip
  this, so attributes you write on them (such as `position` for an exploded view) stay.
  On a trajectory, positions are overwritten every frame.
- **What renders is the evaluated geometry.** A Geometry Nodes modifier on the object
  turns atoms and bonds into geometry using MN's node groups (`Style Cartoon`,
  `Set Color`, ...). An empty tree renders nothing. To change the picture, change the
  attributes on the mesh or the node tree. `look_at` frames the evaluated geometry, so
  a molecule with one chain styled is framed on that chain. The modifier is named
  `"Molecular Nodes"` (with a space); reach its tree with `mol.node_group` or
  `mol.tree` rather than `obj.modifiers[...]`.
- **Two ways to build the tree.** `add_style()` adds a preset branch per call: a style
  node, plus colour and selection nodes as needed. `with mol.tree.reset() as (atoms,
  join):` clears the tree and builds it by hand with nodebpy `>>` syntax, which reaches
  any node group and keeps references to nodes for changing later. `with mol.tree:`
  adds to the existing tree instead of clearing it.
- **One `Canvas`, many entities.** `mn.Canvas` wraps the active Blender scene: engine,
  resolution, camera, world lighting, compositor and output. Load and style molecules,
  then frame them with `canvas.look_at`.
- **Create the Canvas before loading anything.** It loads the Molecular Nodes scene
  preset (camera, lights, world, compositor) into an empty scene. Calling `mn.Canvas()`
  again is safe: it binds to the existing scene and only reloads the preset when the
  scene holds no molecules.
- There is no `mn.Trajectory` any more; MD topologies and trajectories load into
  `mn.Molecule` as well.

```python
import molecularnodes as mn
from molecularnodes.nodes import geometry as mg

canvas = mn.Canvas()
mol = mn.Molecule.fetch("1bna")
mat = mn.material.Default()

# preset branch: material= takes a preset, a datablock or a name; color= a keyword,
# a colour attribute name, RGBA or a hex string, converted when the tree is built
mol.add_style("surface", color="#000000", material=mat)

# by hand, replacing the tree. Inputs here are sockets of a real node tree, so pass
# the datablock (mat.material), not the preset or a material name
with mol.tree.reset() as (atoms, join):
    surface = mg.StyleSurface(material=mat.material)
    atoms >> mg.SetColor(color=mg.ColorCommon()) >> surface >> join

surface.i.quality.default_value = 2  # nodes stay editable after the build
```

## 2. Environment for a script

Always via `uv run` (never bare `python`). In a script that imports `bpy` directly:

```python
import os, tempfile

os.environ.setdefault(
    "BLENDER_USER_EXTENSIONS", tempfile.mkdtemp()
)  # before import bpy
import bpy  # mathutils is importable only after this
import molecularnodes as mn

canvas = mn.Canvas(mn.scene.Cycles(samples=64, device="CPU"), resolution=(1200, 900))
canvas.compositor.device = (
    "CPU"  # Blender 5 defaults the compositor to GPU; aborts without one
)
```

In a source checkout, `assets/nodes.blend` is a build product and only the test suite
refreshes it. Run `uv run nodebpy ensure` before rendering after pulling or changing
nodes, or the script uses old node groups.

Without the `BLENDER_USER_EXTENSIONS` line, an installed MN extension's bundled wheels
shadow the venv. `tests/conftest.py` does the same thing. Keep scratch scripts outside
the repo.

**Inside Blender with the installed extension** (`blender -b --python script.py`), the
package is `import bl_ext.blender_org.molecularnodes as mn`; `import molecularnodes`
fails there. Install headless with `blender --online-mode --command extension install
--enable molecularnodes` (without `--online-mode` Blender refuses to reach the platform).
Do not call `bpy.ops.wm.read_factory_settings()` to reset between renders: it has been
reported to strip the extension's bundled wheels mid-run, so the next `Molecule.load()`
fails on a missing biotite file. Delete the default objects by hand, or use one Blender
process per render.
Don't name a scratch script after a standard-library module (`inspect.py`, `code.py`,
`types.py`, ...). Importing `bpy` imports that module, finds the script instead, and
Blender initialises twice and aborts with `Check failed: !IsGoogleLoggingInitialized()`.

## 3. Minimal still

```python
mol = mn.Molecule.fetch("4ozs")  # .bcif from RCSB, cached
mol.add_style("cartoon", material=mn.material.AmbientOcclusion())
canvas.look_at(mol, viewpoint="front")
canvas.snapshot("4ozs.png")  # returns an IPython Image for PNG/JPEG
```

`snapshot(path=None, frame=None, file_format="PNG", render_scale=100)`. With no path
it renders to a temp file and returns the image (notebooks display it). `frame=` renders
one scene frame and restores the current frame afterwards. TIFF/EXR write the file but
return `None`. The canonical docs versions are in `docs/api/index.qmd` and
`docs/api/rendering.qmd`.

## 4. Canvas settings

| member | meaning |
| --- | --- |
| `engine` | `mn.scene.EEVEE(samples=64, raytracing=True)` or `mn.scene.Cycles(samples=256, device="GPU", denoise=True, denoise_gpu=True)`; also accepts `"EEVEE"` / `"CYCLES"`. Constructor values are written to the scene on assignment. |
| `resolution` | `(x, y)` pixels. `render_scale` is the percentage. |
| `samples` | samples on the active engine. |
| `transparent` | film transparency (alpha background). |
| `background` | world background RGBA; shortcut into the `MN_world_shader` node. |
| `world.hdri_strength` | lighting strength of the preset HDRI. |
| `view_transform`, `exposure`, `gamma`, `look` | colour management. Blender defaults to AgX; use `"Standard"` when colours must come out as specified. `mn.Canvas(view_transform="Standard")` sets it on construction, and setting `Standard` clears the look. Set `look` afterwards to add contrast back. |
| `passes` | render passes: combined, z, mist, normal, position, vector, diffuse_color, emit, environment, ambient_occlusion. Setting it disables every pass not listed, so include `combined` and `z`. |
| `pixel_size` | size of one rendered pixel in nm, for scale bars. Exact for an orthographic camera; at the mid-depth of the entities for perspective. |
| `frame`, `frame_start`, `frame_end`, `frame_range`, `fps` | timeline. Setting `frame` uses `frame_set`, so trajectories update. |
| `camera` | `lens`, `clip_start`, `clip_end`, `rotation` (XYZ Euler in degrees), `basis`, `orthographic`, `ortho_scale` (nm along the longer frame edge, for an orthographic camera), `set_viewpoint(...)`, `frame_points(points, margin)`. |
| `compositor` | `device`, `precision`, denoise settings, `reset()`, `clear()`, `add_annotations()`. |

- `canvas.clear()` deletes every object except cameras and lights (including the
  preset backdrop), purges orphans recursively, and keeps engine, world, compositor and
  render settings. `canvas.load_preset()` reloads the whole preset.
- `Cycles(device="GPU")` tries OPTIX, CUDA, METAL, HIP, ONEAPI and falls back to CPU
  with a warning. EEVEE needs a GPU; the GitHub runners do not have one, so CI-facing
  scripts use Cycles CPU. The first Cycles render on a new GPU type compiles OptiX
  kernels for several minutes, once; it is not hung.
- **Depth of field needs tiny f-stops.** Blender takes the aperture radius as
  `lens * 1e-3 / (2 * fstop)` scene units (the preset's unit scale is 1). Molecular
  scenes are tens to hundreds of units across, so the preset's 50 mm at f/0.35 is a
  0.07-unit aperture and shows no blur. Pick a radius of about 1 % of the focus
  distance and solve for the f-stop: a 70 mm lens focused about 100 units away gave
  visible blur at f/0.02–0.04 in a user's renders.
  ```python
  cam = canvas.camera.camera.data  # the bpy camera
  cam.dof.use_dof, cam.dof.focus_object = True, mol.object
  cam.dof.aperture_fstop = cam.lens * 1e-3 / (2 * 0.01 * focus_distance)
  ```
- `world.reset()` and `compositor.reset()` remove the preset nodes: after them
  `canvas.background` raises `ValueError` and the annotation overlay is gone
  (`compositor.add_annotations()` restores it).

## 5. Loading entities

```python
mol = mn.Molecule.fetch("9MD2")  # format=".bcif", database="rcsb"
af = mn.Molecule.fetch("Q8W3K0", database="alphafold")
pdb = mn.Molecule.load("path/protein.pdb", style="cartoon")  # single structure
traj = mn.Molecule.load("topol.tpr", "traj.xtc", name="md")  # MD topology + coordinates
u_mol = mn.Molecule(u)  # from an MDAnalysis Universe
```

`fetch(code, format=".bcif", cache=download.CACHE_DIR, database="rcsb")`. `load` routes
single files through biotite and topology plus coordinates through MDAnalysis; `style=`
is optional and defaults to no style, leaving the tree empty. In tests use the `fetch`
fixture instead, which loads from `tests/data` and never downloads. `fetch` does not
fall back between formats, and `.bcif` has been reported to 404 for some entries
(5ME2), so a batch script should retry with `format=".cif"`.

## 6. Styles, materials, colour

```python
mol.add_style(
    "surface", selection="protein", material=mn.material.Flat(), color="common"
)
mol.add_style("ball_and_stick", selection="not protein", color=(1.0, 0.5, 0.0, 1.0))
mol.add_style(
    lambda: mg.StyleCartoon(quality=5, loop_radius=0.6), color=lambda: mg.ColorRainbow()
)
```

- **Style names:** `spheres`, `cartoon`, `ribbon`, `surface`, `sticks`, `ball_and_stick`.
  Extra kwargs go to the style node's inputs (`quality`, `scale`, `loop_radius`,
  `sphere`, ...); unknown names raise `TypeError`, unknown style strings `ValueError`.
  `add_style` returns the molecule, so calls chain. There is no `licorice` style: the
  ChimeraX/PyMOL licorice look (a thick round backbone tube) is `ribbon`, whose
  `peptide_radius` defaults to 1.6. `sticks` takes `scale` as the bond radius in Å.
- **Callable style** (`lambda: mg.StyleX(...)`) builds the node itself, so it cannot be
  combined with `selection`, `material` or kwargs (`TypeError`); `color`, `assembly`
  and `name` are fine.
- **Selection** is an existing boolean attribute name first, then an MDAnalysis phrase
  (stored as a managed `sel_N` attribute), an `AtomGroup`, or a callable returning a
  boolean socket (`lambda: mg.IsPeptide() & mg.IsSideChain()`). `polymer` is not an
  MDAnalysis keyword; use `protein or nucleic`.
- **`assembly=True`** instances the style over the file's biological assembly.
- **Materials.** Presets in `mn.material`: `Default(roughness, ao_distance, ao_exponent)`,
  `AmbientOcclusion(distance, exponent)`, `Flat(outline, threshold, thickness)` (no outline unless `outline=True`),
  `Squishy(subsurface_scale, roughness)`, `Transparent(transparency, fresnel, outline_color)`.
  Each instantiation builds an independent datablock (`"Flat.001"`), and its parameters
  are live: `mat.distance = 0.15` changes the next render. Passing the string
  `material="Flat"` reuses one shared datablock, so edits affect every style using it.
  `"Fresnel Outline"` exists only as `mn.material.append_material("Fresnel Outline")`.
  `Transparent` needs the blended surface method, which its recipe sets. To swap the
  material on an existing style: `style.i.material.default_value = mat.material`.
- **Colour.** `color=` takes `"common"`/`"default"` (elements, carbons random per
  chain), `"plddt"`, the name of an existing *colour* attribute, a hex string or colour
  name (`"#00FFCC"`, `"salmon"`, `"pymol:slate"`; see `mn.color.parse_color`), an RGBA
  sequence, a callable returning a colour socket, or a density entity to sample. Any
  other string warns and applies nothing (this replaced a silent black render). Arrays go on directly with `mol["Color"] = rgba_array`.
- **Chain IDs.** `chain_id` is an index into the sorted labels in `mol.props.chain_ids`,
  not the order chains appear in the file.
- **Large distances in AO.** `AmbientOcclusion` shades by `AO ** exponent`. On large
  assemblies raise `distance` for shading of the overall form, and lower `exponent` with
  it: `distance=10, exponent=1` suited a 66 nm particle, while `exponent=10` renders almost
  black. AO whites out on smooth isosurfaces, which have nothing to occlude; use `Default`
  there.
- **Colouring part of a representation.** Do not add the same style once per selection
  to colour regions (a cartoon per section, sticks per nucleotide): each style builds
  its own geometry, so a cartoon or ribbon is cut at every boundary (blocky helix ends,
  stubs at the cuts). Add each style once and colour it from a per-atom attribute:
  ```python
  mol["Color"][mol.universe.select_atoms("chainID A and resid 19-26").ix, :3] = (
      0.1,
      0.7,
      0.7,
  )
  # color=None reads Color; or store under another name and pass color="name"
  mol.add_style("cartoon")
  mol.add_style("sticks", selection="chainID A and resid 19-26")
  ```
  A new attribute needs `atype="FLOAT_COLOR"`: `mol["name"] = rgba` infers a `FLOAT4`,
  which `add_style` rejects (it warns and applies nothing). Cartoon colour follows the
  backbone atoms, so colouring only side-chain atoms leaves the cartoon unchanged.
- **Hiding atoms.** `mol.hide("resname HOH")` leaves atoms out of every style, and
  `mol.show("resname ATP")` or a bare `mol.show()` brings them back. `mol.hidden` is the
  boolean mask, written back like `mol.position`, and `load` and `fetch` take `hide=`.
  Use a style's `selection` for what one style draws, and hiding for atoms no style
  should draw. Styles do not compute with hidden atoms, so `Style HBonds` loses bonds when
  hydrogens are hidden. Calculations and selections still see every atom. There is no
  style input to keep them: in a hand-built tree, set `hidden` to false with a
  `Store Named Attribute` node before a style. `hide()` takes a static selection, so
  give an updating one to a style, and `hidden` cannot name a selection.
- **Spheres in EEVEE.** Point clouds are ray-traced only by Cycles; on other engines
  `add_style` switches `StyleSpheres` from `sphere="Point"` to `"Instance"` for you.
  If you build the tree by hand, set `sphere="Instance"` or `"Mesh"` yourself, and use
  instances whenever point clouds with different materials are joined.

## 7. Framing

```python
canvas.look_at(mol)  # keep current direction, fit the subject
canvas.look_at(
    mol, viewpoint="top", margin=0.15
)  # front, back, top, bottom, left, right, default
canvas.look_at(mol, viewpoint=(90, 0, 45))  # XYZ Euler degrees
canvas.look_at(mol.get_view("chainID A and resid 1-40"))
canvas.look_at(points_xyz)  # any (N, 3) array in world units
```

- `look_at(target, viewpoint=None, margin=0.05)` fits the camera to the evaluated
  geometry without changing where it points; `margin=0` is exact, negative crops.
- `camera.lens` changes after `look_at` invalidate the fit: set the lens first, or call
  `look_at` again.
- **Stale camera basis.** `set_viewpoint` writes `rotation_euler`, but the fit reads
  `matrix_world`, which only updates with the depsgraph. `look_at(entity_or_object,
  viewpoint=...)` is safe because reading the evaluated geometry updates it first.
  `look_at(points_array, viewpoint=...)`, or `set_viewpoint(...)` followed by a separate
  `look_at`, fits against the previous orientation and renders empty or off-centre
  (measured 2026-09-18). Call `bpy.context.view_layer.update()` between the two until
  `look_at` does it itself.
- **Buried ligands.** `canvas.look_at(ligand_points, viewpoint="unobstructed",
  occluders=pocket_points)` finds a clear view into a pocket.
- **Tall subjects in a wide frame.** Roll with the Y angle of an Euler tuple:
  `viewpoint=(90, 90, 0)` is `"front"` turned on its side.
- **Exact scale.** Set `canvas.camera.orthographic = True`, then
  `canvas.camera.ortho_scale` or `look_at`, and read `canvas.pixel_size`. `ortho_scale`
  spans the longer frame edge, so a width in a portrait frame is not the frame width.
  Check a scale bar against a known dimension of the subject.
- `frame_points` extends `clip_end` when the subject would be clipped; if a hand-placed
  camera renders nothing, check `camera.clip_end` first.
- Rotating the subject instead of the camera: leave the camera at `"default"` and
  rotate the object, or use the `viewpoint` tuple in a loop for orbits (section 9).

## 8. Trajectories

Per-molecule playback properties, all stored on the Blender object: `frame`,
`subframes`, `offset`, `average`, `correct_periodic`, `interpolate`. A trajectory with
`n` universe frames and `subframes = s` spans `n * (s + 1) - 1` scene frames.

```python
traj = mn.Molecule(u)
# secondary structure per frame, if cartoon/ribbon needs it
traj.calculations.dssp(updating=True)
traj.subframes, traj.interpolate, traj.average = 1, True, 1
traj.add_style("cartoon", color="common")
canvas.fps = 24
canvas.frame_range = (0, u.trajectory.n_frames * 2 - 1)
canvas.frame = 0
canvas.look_at(traj, viewpoint="top", margin=0.35)
```

`Molecule.frames_to_collection(start=0, stop=None, step=1)` bakes frames into a
collection for the *Animate Frames* node when the timeline route is not wanted.
`set_frame` is what the frame-change handler calls; user code sets `canvas.frame`.

**Playing computed coordinates** (a morph, normal modes, a path from another tool):
load them into the universe as a memory trajectory. The frame manager notices the new
reader, drops frames it cached from the old one and updates the frame count, so no
other call is needed:

```python
from MDAnalysis.coordinates.memory import MemoryReader

mol.universe.load_new(coords, format=MemoryReader, order="fac")  # (frames, atoms, 3), Å
canvas.frame = canvas.frame_start  # a frame change writes the new positions
```

`mol.reset_playback()` also clears the cache. Before 520.3.1, a replaced trajectory showed
stale frames with `interpolate`, `subframes` or `average` on, and the manual `frame`
was clamped to the old frame count. In that version, clear `mol.frame_manager.caches`
and `mol.frame_manager._boxes` yourself, and set `mol.props.n_frames`.

Every frame needs every atom, so for atoms you don't move, repeat their positions.
Hide atoms missing from some states with `mol.hide(mask)` rather than dropping them.

**Morphing between structures.** MN has no morph yet. Linear interpolation (the
`interpolate` setting, *Animate Frames*) is right between MD frames but wrong between
conformations with large rotations: rotating subunits shrink through the middle. For
those:

1. pair atoms across states (e.g. on chain, resid, atom name);
2. superpose each state onto the parts that don't move;
3. move each rotating chain or domain by a screw motion (Kabsch rotation about its axis
   plus a slide along it);
4. interpolate what remains in the moving frame.

Then install the frames as above. `docs/dev/morphing-and-scripting-feedback.md`
compares the ChimeraX, PyMOL and add-on approaches.

## 9. Animations and image sequences

Three routes, pick by what changes between frames:

1. **Timeline only changes** (trajectory playback, keyframed values, `SceneTime` in a
   tree): `canvas.animation(path="out.mp4", frame_start=None, frame_end=None,
   render_scale=100, fps=None, format=None)`. Format is inferred from a `.gif` suffix;
   MP4 is H.264; GIF needs pillow. It locks the interface, renders to a temp directory
   and restores frame, fps, scale and output settings afterwards.
2. **Camera, style or colour change per frame:**
   ```python
   with canvas.record("orbit.mp4", fps=12) as movie:
       for i in range(36):
           canvas.look_at(mol, viewpoint=(90, 0, i * 10))
           movie.render(render_scale=50)
   ```
   `record(path=None, fps=None, render_scale=100, frames_dir=None, overwrite=True)`
   returns a `FrameRecorder`; `render()` writes `%05d.png`, `finalize(path, fps, format)`
   assembles them. The context manager finalises only on a clean exit and only when a
   path was given. `frames_dir=` plus `overwrite=False` resumes an interrupted run.
   All frames must share one resolution.
3. **A few stills at chosen frames:** `canvas.snapshot(path, frame=f)` in a loop.

Long Cycles animations:

- `canvas.scene.render.use_persistent_data = True` keeps the scene in memory between
  frames. The preset leaves it off. A user measured turntables about 40 % faster.
  `Style Surface` still rebuilds every frame.
- **Several GPUs, or a cluster.** A user found one Blender process per GPU faster than
  one process across several GPUs. Two ways to split the frames:
  - stride them: per process, `CUDA_VISIBLE_DEVICES=<i>`, `scene.frame_start = start + i`
    and `scene.frame_step = n_gpus`;
  - let processes claim frames, which also works across jobs that share an output folder:
    write frames with `bpy.ops.render.render(animation=True)`, after setting
    `render.filepath` to the frames folder, `render.use_overwrite = False` and
    `render.use_placeholder = True`.

  Either way, encode the frames afterwards. Neither approach is wrapped by `Canvas`.

## 10. Deterministic renders and tests

- Same-seed Cycles CPU renders are pixel-identical on one platform. Recipe:
  ```python
  canvas.engine = mn.scene.Cycles(samples=32, device="CPU", denoise=False)
  canvas.compositor.device = "CPU"
  ```
  Compare decoded pixels, not PNG bytes (metadata differs). Exactness does not hold
  across platforms or Blender versions.
- **Golden tests** live in `tests/test_render_images.py` with the `golden_canvas`
  fixture (128 x 128, Cycles 256 samples CPU, no denoise, compositor CPU). Pattern:
  fetch, `add_style`, `golden_canvas.look_at(mol, viewpoint=...)`, then
  `assert image_snapshot == _render(golden_canvas, tmp_path)`. Use
  `assembly_image_snapshot` (15 % failing pixels allowed) for full-frame assemblies and
  thin ribbons; the default is 1 % of pixels over 4/255, mirroring Blender's own
  `render_report`. Goldens are in `tests/__snapshots__/test_render_images/`; update
  with `uv run pytest tests/test_render_images.py -k <name> --snapshot-update` and look
  at the PNGs before committing. Failures write `<test>.received.png` and an amplified
  `<test>.diff.png` to `tests/image_failures/` (CI uploads them).
- For tests that only need a render to succeed, copy the `render_canvas` fixture in
  `tests/test_canvas.py`: 32 x 32, Cycles with 1 sample on CPU.
- Whole-structure rotations between platforms are usually a degenerate orientation in
  the tree (principal-component alignment with equal eigenvalues), not render noise.
  Fix the geometry; do not loosen tolerances.

## 11. Renders for pull requests

The 128 px goldens are too small to show a change. Write a script outside the repo,
render at full size, and attach the PNGs with `gh pr create --attach` / `gh pr edit
--attach` as described in the `mn-nodes` skill, section 11. Keep the images out of the
repo.

This recipe gives clean, evenly lit figures from any viewpoint (used for the Align
Molecules PR):

```python
import numpy as np
from molecularnodes.nodes import geometry as mg

canvas = mn.Canvas(
    mn.scene.Cycles(samples=64, device="GPU"),  # falls back to CPU without a GPU
    resolution=(1000, 900),
    view_transform="Standard",  # colours as specified; AgX washes them out
    background=(1, 1, 1, 1),
)
canvas.world.hdri_strength = 1.0  # the preset uses 1.5

ref = mn.Molecule.fetch("4HHB")  # haemoglobin
other = mn.Molecule.fetch("1A6M")  # myoglobin
other.align_to(ref, fixed_selection="chainID A")  # onto the alpha chain

mat = mn.material.AmbientOcclusion()  # one instance, shared by every style
context, focus, moved = (0.6, 0.6, 0.63, 1), (0.35, 0.6, 0.95, 1), (1.0, 0.45, 0.1, 1)
# one cartoon per molecule; the chain colours come from an attribute (section 6)
rgba = np.tile(context, (ref.universe.atoms.n_atoms, 1))
rgba[ref.universe.select_atoms("chainID A").ix] = focus
ref.store_named_attribute(rgba, "chain_color", atype="FLOAT_COLOR")
ref.add_style("cartoon", selection="protein", color="chain_color", material=mat)
other.add_style("cartoon", selection="protein", color=moved, material=mat)
# element colours for the haems, with carbons in their protein's colour
for mol, carbon in ((ref, context), (other, moved)):
    mol.add_style(
        "ball_and_stick",
        selection="resname HEM",
        color=lambda carbon=carbon: mg.ColorElement(c=carbon),
        material=mat,
    )

bpy.context.view_layer.update()
canvas.look_at(ref, viewpoint="back")  # orient
bpy.context.view_layer.update()
canvas.look_at(ref.get_view() + other.get_view(), margin=0.05)  # fit both
canvas.snapshot("overview.png")
canvas.look_at(ref.get_view("chainID A"), margin=0.1)  # close-up, same direction
canvas.snapshot("closeup.png")
```

- **`AmbientOcclusion` is what makes it work.** The default material is lit by the
  preset's key light, so a side facing away from it renders murky, and raising
  `hdri_strength` barely helps. AO shades by how enclosed a surface is, independent of
  light direction, so every viewpoint looks the same. It brightens flat colours, which
  is why the context grey is as dark as 0.6.
- **Pick the viewpoint from a contact sheet.** Render the six named viewpoints at
  `render_scale=25`, tile them with PIL and look, rather than guessing Euler angles.
- **One idea per colour:** neutral grey for context, one saturated colour per subject.
  Show ligands or cofactors (e.g. haem) as `ball_and_stick` coloured by element with
  `mg.ColorElement(c=...)` (`from molecularnodes.nodes import geometry as mg`), which
  keeps carbons in their protein's colour. They make good visual checks, e.g. haems
  landing on each other after an alignment.
- **Before/after panels** keep the viewpoint fixed and only refit. Tile them with PIL
  onto white (the PNGs may have alpha) with a short title per panel.

## 12. Density maps

```python
density = mn.entities.density.Grids.load("map.mrc", style=None)
density.add_style("density_iso_surface", threshold=0.2, material=mn.material.Default())
density.add_style(
    "density_wire",
    threshold=0.4,
    color=(0.1, 0.1, 0.2, 1.0),
    wire_radius=2.0,
    material=mn.material.AmbientOcclusion(),
)
```

- Styles are `density_surface`, `density_iso_surface` and `density_wire`. `Grids.load`
  takes the same `material` and style inputs with `style=`. Without a `threshold`, the
  99.5th percentile of the grid is used, which a user found left cryo-EM maps nearly empty, so
  pass the author's contour level (EMDB lists a recommended one per entry). The default
  colour is green; pass `color=`.
- A map and a model from the same deposition share coordinates. Move both by the same
  offset and they stay aligned.
- `density_iso_surface` draws surfaces at `+threshold` and `-threshold`, so mask a map
  with zeros. A negative fill draws a surface around the whole masked region.
- `wire_radius` is in picometres and `hide_dust` in nm² of island area. A wire around a
  ligand in a 3 nm frame suits `wire_radius=2`.
- Large maps: bin to a manageable grid with `mrcfile` first. 800³ at 1.07 Å binned to 400³
  renders in seconds. Low-pass filter whole-particle views, because the published contour
  of a 2 Å map is too noisy at that scale.
- Caption what the map cannot support. Symmetry averaging draws confident rings and spikes
  on symmetry axes.

## 13. Large assemblies

- Point cloud spheres stay fast: 966k atoms load in about 19 s and render in seconds on a
  GPU. Use `fetch(code, hide="element H")` to leave hydrogens out of high resolution
  models. Every atom stays in memory, so this does not reduce what is loaded.
- `add_style` warns on CA or P trace models, where all-atom styles look sparse. Use
  `cartoon`, or choose an all-atom entry for the same complex.
- Cap memory for heavy runs, such as `Style Surface` on a whole assembly:
  `systemd-run --user --scope -p MemoryMax=36G -p MemorySwapMax=0 timeout 300 uv run ...`.
- Colour by domain and by position around a ring to show subunits of a symmetric shell.
  Compute per-atom RGBA and store it, as in section 6. A ring of N chains cycles cleanly
  through shades when N divides by the number of shades.
- Exploded views: write `position` directly, and split by chain rather than by coordinate,
  because neighbouring chains interdigitate.
  ```python
  position = mol.named_attribute("position").copy()
  position[top_half_chains_mask, 2] += 7.5  # world units
  mol.store_named_attribute(position.astype(np.float32), "position")
  ```
- Cutaways: select atoms on one side of a plane with a boolean attribute. The cut has no
  cap, so mute the far wall or use a perspective view to show that it is a cut.

## 14. Illustrative rendering and compositing

- **Goodsell style.** Use `Flat` with `canvas.compositor.illustrate()`. Depth outlines fire
  on every atom of an all-atom style, so write a chain ID to an AOV and draw from that:
  ```python
  material = mn.material.Flat()
  material.add_aov("chain_shade")
  mol.add_style("spheres", material=material, scale=1.2)
  canvas.compositor.illustrate(outline=False, id_pass="chain_shade")
  ```
  Use pale colours. Keep neighbouring IDs close, such as `ring_position % 3`, because the
  pixel filter blends IDs along edges and a large gap draws a heavier line.
- **Custom trees.** `with canvas.compositor.reset() as (image, output):` builds from
  `nodebpy.compositor` nodes. `canvas.add_aov(name)` and `material.add_aov(name)` add
  float passes for splitting by domain or chain; `r.o.name` reads one from `c.RenderLayers()`.
- The compositor works in linear colour. Raise a tone to the power 0.45 before comparing
  it with a threshold.
- Scale or transform fine line art at about 1:1 and downsample afterwards. Bilinear
  `Transform` aliases it.
- A separate scene can composite a finished image with procedural nodes, such as
  `NoiseTexture(vector=ImageCoordinates(image).o.normalized)`. It still needs a render for
  the Render Layers domain, so use one sample.

## 15. Where to read more

- `docs/api/canvas.qmd`, `docs/api/rendering.qmd`, `docs/api/materials.qmd`,
  `docs/api/styles.qmd`, `docs/api/trajectories.qmd`, `docs/api/mdanalysis.qmd`
  (full trajectory to MP4 walkthrough), `docs/api/blender.qmd` (colour management and
  interface locking).
- Source: `molecularnodes/scene/base.py` (Canvas), `scene/camera.py`, `scene/engines.py`,
  `scene/recorder.py`, `scene/world.py`, `scene/compositor.py`, `material.py`,
  `entities/molecule/base.py` (`add_style`, `fetch`, `load`, frame properties).
- Tests as examples: `tests/test_canvas.py`, `tests/test_render_images.py`,
  `tests/test_add_style.py`, `tests/test_material.py`.
