# Molecular Animation vs Molecular Nodes: what to borrow

Local working report, 2026-12-23. Sources: Molecular Animation at commit `14bf9e4`
(2026-10-24, https://github.com/AmadeusBio-ai/Molecular_Animation, Apache-2.0) read from a
local clone, and Molecular Nodes on `worktree-canvas-timeline` at `d2227d13`. Nothing in
Molecular Animation was run; its films were not watched. Read in full: `docs/framework.md`,
`docs/motion.md`, `docs/principles.md`, the first half of `docs/workflow.md`,
`molanim/timeline.py`, `molanim/morph.py`, the `labels.py` module docstring,
`groups.molecule` and `pipeline.py cmd_motion`. Everything else was read only by its
function list.

## 1. Summary

Molecular Animation (MA) is a production pipeline for narrative science films: one Python
script per film, built headless in Blender 5.2, with a separate label pass and a record of
what each beat is based on. It reads mmCIF with its own numpy layer, builds its own cartoons
and node groups, and depends on no viewer, MN included. It is written to be driven by Claude
Code over Blender MCP. Its convention is 1 Blender unit = 1 Å.

What MN can use is mostly on the storyboard side, and most of it is small:

1. **Depth of field as a fraction of the focus distance**, eased in aperture radius rather
   than in f-stop (section 3.1).
2. **Dolly distance interpolated in log space**, so a dive zooms by a steady percentage per
   frame (section 3.2).
3. **Label ink and halo that switch with the picture's brightness**, which is the dim
   subtitle problem in the timeline gallery (section 3.3).
4. **A camera-aimed cutaway node** with one keyable factor (section 4.1).

The Apache-2.0 licence allows porting code into GPL-3 MN with the notice kept; most of what
is worth taking is small enough to reimplement.

## 2. What Molecular Animation is

| | Molecular Animation `14bf9e4` |
| --- | --- |
| Size | about 6,200 lines of Python and docs in `molanim/`, `pipeline.py`, `tools/`, `docs/` |
| Layers | `molanim.*` pure numpy (tested without Blender); `molanim.blender.*` builds scenes |
| Input | mmCIF files committed with SHA-256 sums; RCSB download only |
| Output | Cycles PNG takes, an EEVEE label pass, MP4 + WebM, posters, a `record.md` per film |
| Authoring | storyboard constants at the top of a shot script; choreography is keyframes on the location channels of controller empties (`Cut`, `Look`, `Path Control`) |
| CLI | `pipeline.py new / build / still / preview / render / deliver / motion / check / doctor` |
| Tested on | Windows 11, one RTX 5060 Ti (README) |

Its stated principles (`docs/principles.md`) that matter here:
- every beat carries an evidence level (experimental, simulation-derived, illustrative), on
  screen, in the script and in the record;
- one coordinate source drives every representation;
- thermal motion comes from physical rates on one film clock, and atoms never move by
  independent noise.

## 3. For the timeline branch

### 3.1 Proportional depth of field

`molanim.timeline.fstop_for(aperture_ratio, lens, distance)` returns the f-stop whose
aperture radius is `aperture_ratio` times the focus distance:
`N = (lens / 1000) / (2 * ratio * distance)`. The channelrhodopsin film uses 0.016. The ratio
is also the angular blur, in radians, of a background far behind the focus plane, so it reads
the same at any scale and needs no knowledge of the 1 nm = 1 m convention.

MN's `Focus` takes an f-stop and eases it with two keys. Blur goes as 1/N, so a pull from the
sharp f/128 to f/0.1 stays sharp until the last few frames. Easing the aperture radius
instead fixes that, and a `blur=` ratio removes the guessing.

### 3.2 Log-distance dives

`camera_path` interpolates the camera's distance to its aim in log space. MN's `Dolly` eases
the camera location linearly, so a long dive covers most of its zoom in the last frames, when
the remaining distance is small.

### 3.3 Labels that stay readable

The label spec (`molanim/blender/labels.py`) has `ink` and `halo` colour pairs for dark and
light shots and a `shot_ink` list of `(frame, 'dark' | 'light')`, so text follows the
picture's brightness, and every label has a soft halo behind it. The timeline gallery's
subtitles are INK on a dark background and barely readable.

### 3.4 Evidence and timescale tags

Each beat has an evidence tag ("ILLUSTRATIVE MORPH · 9GO1 → 9GO2") and, where thermal motion
is shown, the film's clock ("1 s of film ≈ 1 ns"). For MN this could be an optional `tag=` on
clips, printed in the storyboard listing and shown as a corner annotation.

### 3.5 A separate label pass

Labels are rendered as a cheap EEVEE scene of transparent PNGs and composited at encode
time, so one Cycles render gives a labelled and a clean film, and text changes need no
re-render. `label_data()` exports every label, with its 3D anchor projected per frame, as
JSON for a web page to draw over the clean video. Pointers have leader lines that follow
moving anchors; links between two anchors can be dashed to mark a hypothesis. Whether MN's
`Label3D` already draws leader lines was not checked.

This is the largest item: it changes how MN annotations render.

### 3.6 Loops and motion checks

- Orbits that close exactly, a key one frame past each end so velocity is continuous across
  the seam, and a check that frame N + 1 equals frame 1 (`principles.md` section 6).
- `pipeline.py motion` takes the mean absolute difference between consecutive frames and
  flags steps above twice their local median. The gallery is checked only by contact sheets,
  which cannot show a one-frame jump.

## 4. Node-group candidates

### 4.1 Camera-aimed cutaway

`groups.molecule` removes atoms inside a funnel along the camera-to-target line, in front of
the target, and sweeps a vertical section slab in from the front. Atoms on the cut surfaces
turn toward a pale section colour. One factor opens each cut; the shrink band is wide while
the cut moves and 0.3 Å at rest, so no half-size atoms are left on a finished cut. MN has
Select Cube and Select Sphere but nothing aimed at the camera. As a node with an `Open` input
it fits the rule in `canvas-timeline.md` section 5: nodes expose inputs, the timeline keys
them.

### 4.2 Representation changes by radius

Context atoms stay spheres while atoms with a role grow into ball-and-stick on a reveal
factor, sticks appearing only between revealed atoms. `groups.ball_stick` also moves from
ball-and-stick to space-filling on a `Detail` input as the camera pulls back. This is an
alternative to cross-fading two styles with `t.fade`.

## 5. Wider MN features

| MA feature | MN today | Note |
| --- | --- | --- |
| Thermal motion: elastic-network modes with Langevin amplitudes, side-chain χ turns as Ornstein-Uhlenbeck processes scaled by burial, exposure-averaged frames, periodic for loops (`molanim/dynamics.py`, `docs/motion.md`) | Build / Simulate Elastic Network, Animate Wiggle, Set Chi Angle | MA measured per-atom noise stretching lipid bonds by 0.62 Å (median). Animate Wiggle's noise model was not checked against that. |
| Constrained morph: atoms matched across states, then bond lengths, angles and chosen 1-4 distances held while non-bonded atoms are kept apart; reports the worst bond deviation (`molanim/morph.py`, about 100 lines) | `backbone_morph` example waits on a `Morph To Attribute` node | A reference for the Python side of a morph. |
| Coulombic potential from formal charges, ChimeraX `coulombic` defaults (ε = 4r, ±10 kcal/(mol·e)) (`molanim/electro.py`) | APBS grid route (`docs/api/electrostatics.qmd`) | Potential colouring without installing APBS. |
| Procedural bilayer that drops lipids clashing with the protein (`molanim/membrane.py`) | none | |
| Ions diffusing at Brownian rates, kept clear of moving atoms; HOLE-like pore profile (`particles.py`, `pathway.py`) | none | Niche. |
| π lobes over conjugated and aromatic groups (`electro.pi_systems`) | none | Niche. |
| `tools/bpy_lint.py`: flags Blender 2.8-4.x API names, each rule backed by a fact `tools/api_probe.py` checks inside Blender | none | Relevant to `skills/mn-render` for agent-written scripts. |

## 6. Not worth taking

- The mmCIF reader, cartoon builder and secondary-structure estimate: biotite and DSSP cover
  them.
- 1 Blender unit = 1 Å.
- `pipeline.py` as a whole: it is a film-production CLI, not a library feature.
