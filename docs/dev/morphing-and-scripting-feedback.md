# Morphing between conformations, and feedback from a scripted-rendering user (2026-12-23)

A working note for future work. It pulls together three things:

1. A survey of how other tools morph between conformations: a third-party Blender add-on built on MN, ChimeraX, PyMOL, and a user's own script.
2. That user's feedback on scripting MN headless, checked against `main`.
3. A proposed shape for morphing in MN, with the open design questions.

Sources:

- **Superimpose Proteins 0.3.1.** A Blender add-on by Nuria Taberner, licensed GPL-3.0-or-later, received as a zip (`__init__.py` 642 lines, `core.py` 696, `morphnodes.py` 121). It has no public repository that we know of.
- **ChimeraX.** The `src/bundles/morph` bundle from [RBVI/ChimeraX](https://github.com/RBVI/ChimeraX) `develop`, shallow-cloned 2026-12-02. It is about 1,200 lines of Python plus `_morph/morph.cpp`.
- **PyMOL.** `modules/pymol/morphing.py` from [schrodinger/pymol-open-source](https://github.com/schrodinger/pymol-open-source), same date.
- **A user's feedback and scripts.** `molecular_nodes_feedback.md`, `morph/morph.py` (an early standalone version), and logs and a Slurm script from a later version. The later version lives in their own agent skill, `molecular-nodes-animation`, which we don't have. They used MN 520.3.0 (the extension) on Blender 5.3.1, on Linux, rendering headless with Cycles/OptiX on A100 and H100 GPUs. Their project was a V-ATPase rotary-cycle animation (PDB 7U8P → 7U8Q → 7U8R).

None of this code was run. Everything below comes from reading source, logs and rendered previews. MN references were checked against `main` at 4a754bc2.

---

## 1. What MN has today

- **Superposition.**
  - `molecularnodes/entities/molecule/align.py` has `align()` and `AlignResult`. `Molecule.align_to()` is at `base.py:1167` and the `MN_OT_Align` operator is in `ui/ops.py`.
  - Methods: `"sequence"` uses biotite `superimpose_homologs`, which anchors on CA/P atoms and drops outliers iteratively. `"structure"` uses `superimpose_structural_homologs` (3Di), for proteins only.
  - MDAnalysis selection strings choose the atoms on each side. When the two sides have different chain counts, both are joined into one chain (`_as_single_chain`).
  - The fit is applied as the mobile object's `matrix_world` (`align.py:170`). Coordinates are untouched, so the alignment survives frame changes and reloads.
- **Interpolating frames.**
  - The `Animate Frames` node (`nodes/geometry/animate_frames.py`) interpolates linearly between frames that have identical atom order, with optional smoother-step easing.
  - Trajectory playback has subframes, interpolation and periodic correction (`ui/props.py`).
  - Nothing interpolates between two *different* structures, and nothing moves rigid bodies along arcs.
- **Per-frame writes.** `Molecule._update_attributes` (`base.py:1220`) rewrites `position` and the per-frame attributes on every frame change. Anything that stores data on the mesh relative to one pose goes stale when the pose changes.

---

## 2. Superimpose Proteins add-on

### 2.1 How it interfaces with MN

It never imports `molecularnodes` and never touches `Molecule`, the session or the universe. It treats an MN object as a Blender mesh that carries MN point attributes.

- **Reads** with `mesh.attributes[...].foreach_get`:
  - Required: `res_id`, `res_name`, `is_alpha_carbon`.
  - Optional: `chain_id`, `is_peptide` (to skip Ca²⁺ ions named "CA"), `b_factor` (pLDDT), `atom_name`, `sec_struct` (1 helix, 2 sheet, 3 loop).
  - The names are hard-coded at `core.py:10-18`.
  - MN does write `is_alpha_carbon`, `is_peptide` and `sec_struct` under those names (`entities/molecule/reader.py`, `dssp.py`).
  - `res_name`, `atom_name` and `chain_id` are integer codes in MN. The add-on only compares them as integers, which is safe only when both molecules were imported in the same session.
- **Coordinates** are vertex `co` times `obj.matrix_world`.
  - It does not know `world_scale` (0.1). It estimates units per Å from the median distance between consecutive Cα atoms, assuming 3.8 Å, and refuses to run if the two objects differ by more than 5%.
  - To read the pose actually on screen, it temporarily disables every modifier except its own and evaluates the depsgraph, falling back to its own numpy evaluation.
- **Superimpose** sets `matrix_world` on the mobile object, as MN's `align` does.
- **Morph output.**
  - It writes per-vertex displacement attributes `mph<i>_001 … mph<i>_NNN` and `missing_in_reference` onto the MN mesh.
  - It inserts a node-group modifier *before* MN's style modifier, so the styles see the morphed positions.
  - The group has one `Morph` factor slider, t = Morph·N. It adds Σₖ max(0, 1 − |t − k|)·Dₖ to the positions: one Named Attribute node and one weighting subgroup per stored pose.
  - Morph modifiers stack, because the displacements add up.
  - It sets modifier inputs through `modifier.properties.inputs.<id>` on Blender 5.2+, falling back to `mod[id]` on older versions.

**Ways this breaks against MN** (reasoned from the code, not tested):

- **Trajectories:** on a frame change MN rewrites `position` (`base.py:1231-1239`), but the displacements were made against the pose shown when the morph was built.
- **Reloads:** a reload or a change in atom count leaves the `mph*` attributes stale or removes them.
- **DSSP:** if `sec_struct` is updated per frame, the add-on only ever sees the value from when the morph was built.
- **Separate sessions:** integer residue-name codes from different sessions may not agree.

All of these follow from working on the mesh after import instead of through the universe. Morphing in MN should be built against the universe, as `align.py` is.

### 2.2 Superposition (`core.compute`)

- **Pairing:** `difflib.SequenceMatcher` on residue-name codes, keeping only matching blocks of at least 5 residues. A block is cut wherever one chain's numbering jumps and the other's doesn't (`match`). It picks the single chain pair with the most matches, unless the user fixes the chains.
- **Fit:** Kabsch with iterative outlier rejection (`fit`): a 2 Å cutoff and up to 5 cycles. If the mobile object is already close ("Keep current alignment"), the first fit uses only pairs already within the cutoff, so a good alignment isn't recomputed from scratch.
- **Filters:**
  - minimum pLDDT on each side (`b_factor`), for AlphaFold models;
  - a res_id range, to fit on one domain.
- **Report:**
  - matched, candidate and used counts, and the RMSD;
  - residue ranges deviating more than the cutoff, in reference numbering;
  - "gaps filled by the mobile model": runs that are modelled in the mobile structure, missing from the reference, and next to consecutive reference residues, with how far off their anchors are.

**Against MN.** MN's biotite path is stronger: better alignment, multiple chains, and a structure mode. Most of the add-on's filters can already be expressed as selections:

| Add-on option | MN equivalent | Status |
|---|---|---|
| pLDDT cutoff | `protein and prop tempfactor > 70` | MDAnalysis accepts `tempfactor` in `prop` selections (checked). Not checked: whether every MN import path fills `tempfactors`. |
| Fit on a domain | `resid 50:200` | Works today |
| Outlier cutoff | Done internally by biotite | Not exposed |
| Keep current alignment | none | Niche; skip |
| Deviation report | none | **Worth adding** (below) |
| Flag residues missing from the reference | none | **Worth adding** (below) |

### 2.3 Morph (`core.build_morph`)

1. **Pair residues** as in 2.2, then pair atoms by (reference res_id, atom name) using a `res_id*4096 + atom_name` key. Without atom names it uses Cα only.
2. **Rigid pieces:**
   - Take runs of the same helix or strand label from `sec_struct`. Without `sec_struct`, use fixed 30-residue chunks.
   - Inside each run, grow a piece from at least 4 residues while a single rigid fit to the reference stays within `split_rmsd` (1 Å by default). Residues that fit no piece stay flexible.
   - Pieces that touch lose `gap` residues at the join (`leave_hinge_zones`), which then blend.
   - If nothing fits, the whole chain is flexible.
3. **Screw motion per piece** (`screw_params`, `screw_apply`): the rotation axis is the eigenvector of R with eigenvalue 1. The motion is a rotation θ about that axis plus a slide τ along it, with a point on the axis from `pinv(I − R)·(t − τu)`. At fraction s: rotate by sθ about the axis and slide by sτ.
4. **Weights** (`build_weights`): residues inside a piece get weight 1 for it. Others blend linearly, by chain index, between the nearest pure pieces on each side.
5. **Anchor shift** (`anchor_shift`): small rigid translations of whole pieces, up to 40 rounds, so no loop between two pieces is pulled beyond 0.97 × its contour length (interpolated between start and end bond lengths).
6. **Final-frame residual:** the difference between frame 1.0 and the reference atoms, interpolated along the chain for unmatched residues, added in proportion to s. The last frame then lands exactly on the reference wherever the reference has atoms.
7. **Relaxation per frame** (`relax_chain`, up to 300 iterations, on Cα):
   - consecutive Cα distances held at the interpolated value;
   - Cα(i)–Cα(i+2) distances kept within 4.5–7.5 Å;
   - flexible residues pushed to at least 4 Å from non-neighbours, never more than 90% of their starting distance, so contacts that already exist are left alone;
   - residues in rigid pieces take only 12% of each correction;
   - the offsets carry from frame to frame and fade to zero for matched residues as s⁴, so the last frame is exact.
8. **Report:** frames; matched and unmatched residues; rigid pieces and how many residues they hold; the largest Cα bond change; the largest anchor shift; the closest non-local Cα pair at the start and at worst, with a warning below 3 Å; and the residue ranges missing from the reference.

**Limits:**

- one chain per morph;
- segmentation and relaxation look only at Cα, so side chains follow residue weights and can clash;
- the clash step builds an all-pairs Cα distance matrix, which will slow down on big chains;
- the quality of the paths hasn't been checked by us.

---

## 3. PyMOL

`cmd.morph` in pymol-open-source is a docstring followed by `raise pymol.IncentiveOnlyException()`. The default method, RigiMOL, is closed source. Even `method="linear"` sits behind the stub.

The docstring is all there is to learn from:
- objects that differ are matched by sequence alignment;
- `refinement` (default 3) sets the number of "sculpting" cycles that clean up distorted intermediate frames;
- `state1=0` morphs through all N states and back to the first.

No code to compare.

---

## 4. ChimeraX `morph`

Command: `morph structures frames 50 wrap rate linear method corkscrew cartesian false same false coreFraction 0.5 minHingeSpacing 6 colorSegments colorCore …`. The docstring calls it the "Yale Morph Server algorithm" (Krebs & Gerstein, *Nucleic Acids Res.* 2000).

### 4.1 Atom pairing (`segment.py`)

It tries three strategies in order:

- **`segmentHingeSame`** (`same true`): same chain ID, residue number and atom name.
- **`segmentHingeExact`:**
  - Chains are paired by ID if the ID sets match, otherwise by order.
  - It requires the same number of residues and atoms per residue, and fails otherwise.
  - It also splits by structure category: protein, ligand, solvent.
- **`segmentHingeApproximate`:**
  - The chain counts must match; chains are paired by ID if the ID sets match, otherwise by order.
  - Each chain pair is aligned with Needleman–Wunsch (MatchMaker, BLOSUM-62 or "Nucleic").
  - Atoms are paired within aligned residues by `_residue_atom_pairing`: a breadth-first walk from the atom bonded to the previous residue, matching names along bonds, then pairing any remaining atoms by name alone.
  - Afterwards, residues outside the sequences (ligands, metals, glycans) are paired if they are bonded to the same paired residues (`_add_bound_residues`), repeated until nothing changes.
- **Unpaired atoms are deleted** from the morph model. The output topology is the intersection of the inputs.

### 4.2 Segmentation (`sieve_fit.py`, `hinge.py`)

- **Sieve fit per chain:**
  - Fit on alignment atoms: CA, then P, N, C, O5′, O3′, with more atoms per residue for very short lists.
  - Remove the worst-fitting residue, refit, and repeat until `core_fraction` (50%) is left or the RMSD drops below 0.1 Å.
  - Residues left are flagged `_in_morph_core`.
- **Hinges:** wherever the chain switches between core and non-core and *both* runs are at least `min_hinge_spacing` (6). Shorter runs merge into the previous run.
- **Segments:** the chain is cut at the hinges into consecutive segments. Every residue is in exactly one segment; there is no separate "loop" class.

### 4.3 Interpolation (`interpolate.py`, `interp_residue.py`, `motion.py`)

- **Per segment:** a rigid fit from start to end on its alignment atoms, then the motion parameters.
  - **Corkscrew** (default):
    - axis and angle come from the transform; translation along the axis = dc·axis;
    - the centre is set so the segment centroid traces a helical arc from c0 to c1;
    - below 0.1° of rotation it falls back to linear, to avoid numerical trouble (their bug #2928).
  - **Linear:** rotate about c0 and translate c0 straight to c1.
- **Undo segment motion first** (`reverse_motion`): the final coordinates are transformed back by each segment's inverse fit. That leaves only the internal change in shape, expressed in the starting frame.
- **Per residue, choose how each atom is interpolated** (`internal_residue_interpolator`, unless `cartesian true`):
  - atoms bonded to neighbouring residues (or an arbitrary atom, if there are none) are interpolated in x/y/z;
  - every other atom is reached by walking bonds outward; where three already-placed atoms are available, its bond length, angle and dihedral are interpolated (dihedral the shortest way round) and it is rebuilt with `dihedral_point`;
  - everything else falls back to x/y/z;
  - the plan is built once and run in C++ (`_morph.interpolate_dihedrals`).
- **Each frame:**
  1. copy the start coordinates;
  2. interpolate each residue between the start and the motion-removed end;
  3. apply fraction f of each segment's rigid motion (`apply_rigid_motion`, C++).
- **Last frame** is the target coordinates exactly.
- **Rates:** `linear`, `sinusoidal` (slow, fast, slow), `ramp up`, `ramp down`.
- **More than two structures:** they are morphed in sequence, recomputing segments for each pair; `wrap` returns to the first.
- **Output:** a copy of the first structure with one frame per step, played with the coordset slider. `colorSegments` gives each segment a random colour; `colorCore` colours the core.

**Missing from ChimeraX:**

- no clash or over-stretch handling;
- hinge joins are interpolated in x/y/z inside the moving frame, so they can stretch a little;
- unpaired parts are dropped, not carried along.

### 4.4 Licence

Each file's header decides:

- `morph.py` and `util.py`: LGPL-2.1.
- `motion.py`, `interpolate.py`, `interp_residue.py`, `segment.py`, `sieve_fit.py`, `hinge.py`: the restrictive ChimeraX header ("license agreement containing restrictions on its disclosure, duplication and use").

**Do not port code from those files.** Re-implement from the published algorithm and the description above.

---

## 5. The user's `morph.py`

Purpose: a smooth loop through V-ATPase rotary states, rendered with MN. It is about 450 lines, mostly scene and labelling code; the morph itself is about 60 lines.

- **Loading:** `Molecule.fetch` tries `.bcif`, then `.cif`, because some entries returned 404 as `.bcif`.
- **Atom matching:**
  - key on (chainID, resid, name) and keep atoms present in *every* state; the log reports 69,827 / 62,638 / 62,638 atoms, with 62,425 shared;
  - hide the rest with `mol.hide(~shown)`, so nothing appears or vanishes.
- **Superposition onto the stator:**
  - Kabsch on the Cα of chains not yet marked as rotor;
  - then any chain whose own Kabsch rotation between states is more than 60° is marked rotor;
  - repeat up to 3 times, until the set stops changing.
  - The log shows rotor chains `H L b c d g h i j k l m n o p`, turning about 120–127° per step.
- **Rigid units are chains**, all rotor chains together forming one screw.
- **`Screw` class:**
  - Kabsch R, t; rotation vector via scipy; axis n; slide = t·n;
  - axis point from `lstsq(I − R, t − slide·n)`, moved to the point nearest the centroid;
  - `at(Xi, Xj, s)`: map Xj back into the frame of Xi (undo the slide, apply Rᵀ), blend linearly in that frame, then rotate by s·rotvec and slide by s·slide.
  - This is ChimeraX's "undo the motion, interpolate, reapply a fraction" in x/y/z for one rigid group.
- **Stator** atoms are blended linearly.
- **Timeline:**
  - hold each state for `--hold` frames, then morph over `--morph` frames with smootherstep easing;
  - it loops k → k+1 mod n, so 1 → 2 → 3 → 1 is seamless;
  - frame 0 is a copy of frame 1, so trajectory frame f lines up with scene frame f.
- **Installing the result:**
  - It builds a full `(frames, atoms, 3)` array: every atom at its state-1 position, overwritten for the shared atoms.
  - Then `mol.universe.load_new(traj, format=MemoryReader, order="fac")`, `mol.frame_manager.caches.clear()`, `mol.frame_manager._boxes.clear()`, `mol.reset_playback()`.
  - **This is the private-API problem in their feedback.**
- **Scene code that could be useful to MN:**
  - **pivot on the rotor axis:** an empty parented to the molecule, halfway up the complex;
  - **camera basis from the structure:** rotor axis vertical with the V1 head up, looking toward subunit a, via `cv.camera.set_basis`;
  - **three sun lamps fixed relative to the camera:** key, fill and a cool rim light, so lighting doesn't change as the molecule sways;
  - **framing over the whole clip:** `evaluated_points` at 18 frames, subsampled, passed to `cv.look_at(..., margin=0.12)`;
  - **depth of field** focused on the pivot;
  - **multi-GPU:** one Blender process per GPU, with `CUDA_VISIBLE_DEVICES` and `frame_start`/`frame_step` striding;
  - **post-processing:** labels, a progress indicator and a legend drawn with PIL, composited over a radial-gradient background, then encoded.
- **The later skill version** (seen only in logs and the Slurm script) adds:
  - `--view "turn x 90; turn y -90"` (ChimeraX view import);
  - `--membrane <selection>` with colours: "belt score 0.75 over 326 exposed residues", about 5,000 lipids;
  - `--palette` JSON with per-chain colours and alternating shades;
  - `--style spheres`, `--look plastic`, `--tone high`, `--saturation`, `--lights`, `--dof`, `--push`, `--fade`, `--repeat`, `--sway`;
  - "levelled the view by 7.4 deg";
  - `--claim --render-only`, then `--assemble`, for frame claiming across jobs.

  It also reports "moving chains", per-chain rotations in each step, and the depth of field it chose (for example f/0.04375 with focus 1026 Å away).

---

## 6. The three approaches compared

| | Superimpose Proteins | ChimeraX | User script |
|---|---|---|---|
| Atom pairing | `difflib` on one chain pair; residue number + atom name | same / exact / Needleman–Wunsch per chain; bond walk; ligands by bonding | (chain, resid, name) present in all states |
| Unpaired atoms | kept and flagged; carried by blending and relaxation | deleted | hidden |
| Multiple chains | no | yes | yes |
| More than two states | stacked modifiers | yes, with `wrap` | yes, looping |
| Rigid units | helix/strand runs grown while within an RMSD threshold | sieve-fit core plus hinges ≥ 6 residues | whole chains, split into rotor and stator automatically |
| Rigid path | screw | corkscrew (screw) or linear | screw |
| Remaining change in shape | blended by chain position, plus a final-frame correction | interpolated per residue by bond length, angle and dihedral, with motion removed first | interpolated in x/y/z with motion removed first |
| Side chains | follow residue weights | keep their geometry (dihedrals) | x/y/z |
| Clash / stretch control | anchor shift plus Cα relaxation | none | none |
| Easing | linear keyframes | linear, sinusoidal, ramp up, ramp down | smootherstep |
| Output | displacement attributes plus a node group | multi-frame model | MDAnalysis memory trajectory (private API) |

The user's feedback calls morphing "arguably the most common 'animate a structure' request in structural biology". It names the usual mistake, linear interpolation making rotating subunits shrink through the middle, and asks for `Molecule.morph([states], method="linear"|"rigid_body")`.

---

## 7. Proposed shape for morphing in MN

### 7.1 Enabler: a public trajectory setter (do first)

Something like `Molecule.set_trajectory(coords: np.ndarray, ...)`. It would:

- load an MDAnalysis `MemoryReader` with frames × atoms × 3, in Å;
- clear `frame_manager.caches` and `_boxes` (`entities/molecule/helpers.py:95-98`);
- call `reset_playback()` (`base.py:711`).

It is small, useful on its own (computed paths, normal modes, external tools), and the morph would build on it.

### 7.2 `Molecule.morph_to` / `mn.morph`

```python
mol.morph_to(other_or_list, frames=60, rigid="chain" | "hinge" | "none",
             interpolate="internal" | "cartesian", unpaired="drop" | "keep",
             wrap=False, selection=None)
```

Output: frames on the first molecule via 7.1. Playback, subframes, Ease nodes and `Animate Frames` already cover ChimeraX's rate options, so there's no `rate` argument. (Optionally, hold frames could be added.)

Pipeline:

1. **Pair residues and atoms.**
   - Start with exact (chain, resid, atom name), as the user script and ChimeraX "same" do.
   - Otherwise reuse `align.py`'s biotite `superimpose_homologs` path (it returns anchor indices) and extend to all atoms by atom name within paired residues.
   - Chains are paired by ID when the ID sets match, otherwise by order, as ChimeraX and `align.py` already do.
2. **Superpose** each state onto the first (as in `align`), optionally on a selection, such as the user's "stator".
3. **Rigid units:**
   - `"chain"`: per chain (best for multi-subunit machines). Optionally merge chains that share a transform.
   - `"hinge"`: sieve fit plus hinge splitting (works without `sec_struct`; suits MD topologies and nucleic acids).
   - `"none"`: linear blending only.
4. **Rigid path:** a screw per unit. Reuse one implementation for chains and segments.
5. **Remaining change in shape:**
   - Undo each unit's motion first (ChimeraX, user script).
   - Then interpolate either x/y/z, or bond length/angle/dihedral per residue using the universe's bond graph.
   - Atoms with no dihedral fall back to x/y/z.
6. **Optional relaxation** (from the add-on): consecutive Cα distances, i to i+2 limits, clash repulsion for flexible residues, and a correction so the last frame is exact. This is a later stage; it needs care with performance (all-pairs distances).
7. **Unpaired atoms:** `drop` (ChimeraX) gives the intersection topology. `keep` needs the add-on's approach: carry them along with neighbouring weights plus relaxation. It's harder, but matters for crystal-vs-AlphaFold morphs where loops are missing.
8. **Diagnostics:** store segment and core attributes (`morph_segment`, `morph_core`) so users can colour the segmentation, as ChimeraX's `colorSegments` / `colorCore` do. Report the largest bond change and the closest non-local contact.

### 7.3 Open questions

- `unpaired="drop"` or `"keep"` by default?
- A method on `Molecule`, or a function taking several molecules? (Their request was `Molecule.morph([states])`.)
- Where should the user pick it in the GUI: next to `Align Molecules`?
- Do the frames go into the existing trajectory machinery (preferred), or into an `Animate Frames` collection?
- Do we need a C++/numba path for the bond-length/angle/dihedral rebuild? ChimeraX needed C++. Rebuilding is sequential within a residue but independent across residues, so it can be vectorised over residues.

---

## 8. Superposition additions (small)

1. **Deviation attribute after `align`:** store the distance from each atom to its fitted partner as an attribute (for example `align_deviation`, in Å) and report deviating residue ranges in the operator. Coloured with the existing attribute colour nodes, it shows where two conformations differ.
2. **A missing-in-reference flag:** a boolean attribute for residues in the mobile structure with no partner in the fixed one.
3. **Tooltip and docs examples** for selections: `protein and prop tempfactor > 70` (AlphaFold) and `resid 50:200` (one domain). First check that `tempfactors` is filled for every import path.

---

## 9. The user's feedback, checked against `main` (4a754bc2)

### 9.1 Bugs and sharp edges

| # | Report | Finding | Action |
|---|---|---|---|
| 1 | Depth of field barely works at molecular scale. The scene is in nm but the aperture is derived from focal length in mm. f/0.3 and f/0.15 differed by 0.5 grey levels. Their fix: `fstop = lens·1e-3 / (2·aperture)` with an aperture about 1/1000 of the focus distance, so f-stops of about 0.01–0.04. | **Valid.** Nothing in `molecularnodes/scene/` touches depth of field. | `canvas.depth_of_field(focus=obj_or_point, strength=...)` that scales the aperture to the focus distance, plus a note in the `mn-render` skill. |
| 2 | Replacing coordinates needs private API (`load_new` + clearing `caches` and `_boxes` + `reset_playback`). | **Valid; reproduced 2026-12-23 on 1BNA with a 4-frame memory trajectory.** Interpolation and averaging read the frame cache, which survives `load_new`. With `subframes=1, interpolate=True`, returning to a frame after replacing the trajectory gave positions 15 Å off. With plain playback, fresh frames were read and the result was correct. `reset_playback()` only resets the playback properties; it doesn't touch the caches, so the user's call to it isn't needed. The workaround is recorded in `skills/mn-render` §8. | §7.1. The setter must clear `caches` and `_boxes`. |
| 3 | `fetch(code, format=".bcif")` returns 404 for some entries (5ME2). | **Plausible.** `fetch` (`base.py:1078`) has no fallback. 5ME2 not tested. | On 404, fall back `.bcif` → `.cif` → `.pdb`, or raise an error suggesting it. |
| 4 | Default density threshold too high for cryo-EM maps. | **Confirmed:** `grids.py:402` uses `np.quantile(grid, 0.995)`. | Use the EMDB recommended contour when the map came from EMDB (it's in the entry metadata); otherwise mean + 3σ or similar. |
| 5 | Density surfaces green by default; `Transparent` preset muddy on maps. | **Confirmed green:** `density_style_surface.py:134`, (0.20, 0.51, 0.13). Transparent preset not checked. | A neutral default colour; a transparent preset that keeps the `Color` attribute (they used Principled BSDF with alpha). |
| 6 | `wire_radius` in picometres. | **Confirmed** (docstring, `density_style_wire.py:40`). The default is now 1.0 (`:109`); they quote 5. | Change to Å like other inputs (a breaking change), or document it prominently. |
| 7 | Modifier not named `"MolecularNodes"`. | **Not a bug:** it's `"Molecular Nodes"` with a space (`entities/base.py:254`), and `mol.node_group` (`:226`) and `mol.tree` (`:241`) exist. | Document `mol.node_group` / `mol.tree` in the scripting docs. |

### 9.2 Things they say weren't obvious from the docs

| Item | Already covered? | Action |
|---|---|---|
| Inside Blender, import is `bl_ext.blender_org.molecularnodes` | **Yes:** `skills/mn-render/SKILL.md:92`, `docs/api/index.qmd` | They hadn't seen the skill. Consider making it more prominent on the scripting landing page. |
| `polymer` isn't an MDAnalysis keyword; use `protein or nucleic` | **No.** (The only `polymer` hits are unrelated.) | Add to the selection docs and the skill. |
| Canvas template's AgX "Medium High Contrast" desaturates pastels | **Partly:** `Canvas(view_transform=..., look=...)` exists (`scene/base.py:175`, `:229`), but nothing explains the symptom | Add a "washed-out colours" note to the rendering docs and the skill. |
| Licorice style exists but isn't called that (`ribbon` with `peptide_radius` ≈ 1.5 Å); `sticks` `scale` is the bond radius | **No:** "licorice" appears nowhere | Add a `licorice` alias or preset, and document `scale`. |
| `add_style(material=...)` accepts a plain `bpy.types.Material` | **Yes**, in API docs and both skills | None, beyond visibility. |
| `entity_id` attribute for colouring copies of a subunit | **Yes:** `docs/attributes.qmd` | Maybe an example. |
| First Cycles render on a new GPU compiles OptiX kernels (4–5 min) | Not ours | One line in the rendering docs. |

### 9.3 Feature requests, in their order

1. **Morphing:** §7.
2. **Membrane helper:**
   - Their request: `mn.membrane(mol, normal=..., center=..., radius=...)`, a coarse-grained bilayer point cloud with the protein's footprint cleared.
   - Orientation from OPM or PDBTM, or a hydrophobic-belt search (they built the search).
   - Lipids: one head bead and two five-bead tails each.
   - Cutaway: a wedge cut toward the camera, plus a radial fade.
   - About 5,000 lipids for V-ATPase.
   - MN has nothing like this; `docs/example_animations.qmd` only mentions membrane trajectories.
   - The biggest new piece of work. Could be a node group (instanced beads on a disc, removing points inside the protein's footprint via proximity) plus a Python function that finds the orientation.
3. **Studio presets for Canvas:**
   - Bundles of lighting, background, material and look: "glossy plastic", "Goodsell flat", "dark rim-lit".
   - They spent most of their iteration time on lighting ratios, sun angles, roughness and clear coat, AgX look, saturation and backdrop.
   - Their lighting pattern is reusable: three suns fixed to the camera's basis (key 3.2, warm, 12° angle; fill 0.8, cool; rim 6.0, cool blue), with `--lights 3.8 0.8 4.5 6` in the later version.
   - Could build on the existing Canvas templates.
4. **Frame-claiming render helper:**
   - `render.use_placeholder = True` with `use_overwrite = False`, one Blender process per GPU.
   - Separate processes were faster per frame than one process using several GPUs.
   - Either `canvas.render_frames(dir, claim=True, gpus=...)`, or a recipe in `mn-render`.
5. **ChimeraX / PyMOL view import:**
   - Accept a ChimeraX `view matrix` (or `turn` commands) and PyMOL `get_view()` (18 floats: 3×3 rotation, camera-space origin offset, model-space origin, clipping planes, orthographic flag) in `canvas.look_at` / `set_basis`.
   - Small and well-defined.

### 9.4 Performance notes (theirs)

- `scene.render.use_persistent_data = True`: about 40% faster turntables. Not in the skill or docs; add it to `mn-render`.
- The surface style recomputes every frame. A 60k-atom complex took about 10 s per 1080p frame per GPU at 128 samples. Atom spheres at 384 samples took about 25 s per frame on A100/H100.
- 594 frames at 1080p took 75 min on one 4×H100 node.
- One process per GPU beats one multi-GPU process.

### 9.5 Other notes from their logs

- Every run logs `databpy.nodes` deprecation warnings from `nodes/_utils.py`. Already removed on `main` (#1351).
- biotite warnings about `auth_comp_id`/`auth_atom_id` falling back to `label_*`, and missing `pdbx_formal_charge`, on locally downloaded 7U8P/Q/R `.cif` files. These are probably benign, but they make headless logs noisy.

---

## 10. Suggested order of work

**Quick wins (about an afternoon each):**

1. `Molecule.set_trajectory` (§7.1).
2. `fetch` format fallback (§9.1 #3).
3. A depth-of-field helper plus a skill note (§9.1 #1).
4. Docs and skill additions:
   - `polymer`, the washed-out-colours note, licorice and `sticks` `scale`;
   - `mol.node_group` / `mol.tree`;
   - `use_persistent_data`, frame claiming, OptiX first-compile.
5. Density defaults: EMDB contour or mean + 3σ, a neutral colour, `wire_radius` units (§9.1 #4–6).
6. Deviation and missing-in-reference attributes after `align` (§8).

**Medium:**

7. ChimeraX / PyMOL view import (§9.3 #5).
8. Frame-claiming render helper (§9.3 #4).

**Large:**

9. Morph, in stages:
   - exact pairing, per-chain screw, x/y/z interpolation (about the user's script, generalised);
   - then hinge segmentation and bond-length/angle/dihedral interpolation;
   - then sequence-based pairing and relaxation.
10. Membrane helper (§9.3 #2).
11. Studio presets (§9.3 #3).

## 11. Credit and licences

- **Superimpose Proteins** is GPL-3.0-or-later, compatible with MN. If any of it is ported, credit the author (Nuria Taberner).
- **ChimeraX:** re-implement from the algorithm; see §4.4.
- **The user's `morph.py`:** they offered to share their screw-motion code. Ask before using it, and credit them.
- Their full skill (`molecular-nodes-animation`) wasn't in what we received. Ask for it if the membrane, palette, `--look` or `--view` code is wanted.
