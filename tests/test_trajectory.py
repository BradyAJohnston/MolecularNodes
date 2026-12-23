import itertools
import os
import pickle
import tempfile
from types import SimpleNamespace
import bpy
import databpy
import MDAnalysis as mda
import numpy as np
import pytest
from bpy_extras import anim_utils
from nodebpy.nodes.geometry import SetPosition
from numpy.testing import assert_almost_equal
import molecularnodes as mn
from molecularnodes.blender.registered import object_props, object_uuid
from molecularnodes.entities import Molecule
from molecularnodes.handlers import update_frame_fcurves
from molecularnodes.nodes.geometry import Force, Velocity
from molecularnodes.session import get_session
from .constants import data_dir
from .utils import NumpySnapshotExtension, mn_ops, scene


def _atoms(u: mda.Universe) -> mda.AtomGroup:
    """All atoms of a universe, which MDAnalysis types as optional."""
    assert u.atoms is not None
    return u.atoms


def _mesh(obj: bpy.types.Object) -> bpy.types.Mesh:
    """The mesh data of a molecule or frame object."""
    assert isinstance(obj.data, bpy.types.Mesh)
    return obj.data


def _get_molecule(uuid: str) -> Molecule:
    """The Molecule with this uuid in the session, as restored from a file."""
    mol = get_session().get(uuid)
    assert isinstance(mol, Molecule)
    return mol


pytestmark = [
    pytest.mark.filterwarnings("ignore:.*Empty string to select atoms.*:UserWarning"),
    pytest.mark.filterwarnings(
        "ignore:.*Unknown masses are set to.*:PendingDeprecationWarning"
    ),
]


def dummy_calculation_for_pickle_test(universe):
    """Module-level function for testing calculations pickling."""
    return universe.atoms.positions.mean(axis=0)


class TestMoleculeSingleStructure:
    @pytest.fixture
    def mol(self, fetch) -> mn.Molecule:
        return fetch("4ozs")

    def test_positions(self, mol: mn.Molecule):
        pos_0 = mol.position
        mol.position -= mol.centroid()
        pos_moved = mol.position
        assert not np.allclose(pos_0, pos_moved)
        # changing the scene frame calls set_frame() on all entities; a
        # single-frame structure should keep manually modified positions
        # rather than having them reset to the universe coordinates
        scene().frame_set(1)
        scene().frame_set(0)
        assert_almost_equal(pos_moved, mol.position)


class TestTrajectory:
    @pytest.fixture(scope="module")
    def universe(self):
        top = data_dir / "md_ppr/box.gro"
        traj = data_dir / "md_ppr/first_5_frames.xtc"
        u = mda.Universe(top, traj)
        return u

    @pytest.fixture(scope="module")
    def universe_with_bonds(self):
        top = data_dir / "md_ppr/md.tpr"
        traj = data_dir / "md_ppr/md.gro"
        u = mda.Universe(top, traj)
        return u

    @pytest.fixture(scope="module")
    def univ_across_boundary(self):
        topo = data_dir / "martini/dode_membrane/topol_nowat.gro"
        traj = data_dir / "martini/dode_membrane/traj_imaged_dt1ns_frames_1-10.xtc"
        u = mda.Universe(topo, traj)
        return u

    @pytest.fixture(scope="module")
    def session(self):
        return mn.session.get_session()

    def test_include_bonds(self, universe_with_bonds):
        traj = mn.entities.Molecule(universe_with_bonds)
        assert len(traj.data.edges) == 28015

    def test_frames_to_collection(self, universe):
        traj = mn.entities.Molecule(universe, name="TestFramesToCollection")
        n_frames = traj.universe.trajectory.n_frames
        n_atoms = _atoms(traj.universe).n_atoms

        # bake every frame
        frames = traj.frames_to_collection()
        assert len(frames.objects) == n_frames
        # each frame object has one vertex per atom
        for obj in frames.objects:
            assert len(_mesh(obj).vertices) == n_atoms

        # a baked frame's positions match the universe at that frame
        traj._uframe = 2
        expected = traj._scaled_position
        got = databpy.named_attribute(
            frames.objects[f"{traj.name}_frame_0002"], "position"
        )
        assert np.allclose(got, expected)

        # a stepped range bakes fewer frames, and re-baking replaces (not appends)
        stepped = traj.frames_to_collection(start=0, stop=4, step=2)
        assert stepped is frames
        assert len(stepped.objects) == 2

        # step must be positive
        with pytest.raises(ValueError):
            traj.frames_to_collection(step=0)

    def test_frames_to_collection_attributes(self, universe):
        traj = mn.entities.Molecule(universe, name="TestFramesAttributes")
        traj.selections.from_string("around 3.5 protein", name="near")
        traj.selections.from_string("resid 1", name="first", updating=False)
        traj.calculations["x"] = lambda u: _atoms(u).positions[:, 0].copy()
        traj.calculations.add(
            "frame_number",
            lambda u: np.full(_atoms(u).n_atoms, u.trajectory.frame),
            updating=False,
        )
        scene().frame_set(1)
        traj._uframe = 0
        frame_number = traj.named_attribute("frame_number").copy()

        frames = traj.frames_to_collection()
        for frame in range(traj.universe.trajectory.n_frames):
            obj = frames.objects[f"{traj.name}_frame_{frame:04d}"]
            traj._uframe = frame
            # selections and updating calculations are evaluated at the frame
            assert np.array_equal(
                databpy.named_attribute(obj, "near"),
                np.isin(
                    traj.atoms.ix, traj.universe.select_atoms("around 3.5 protein").ix
                ),
            )
            assert np.array_equal(
                databpy.named_attribute(obj, "first"), traj.atoms.resids == 1
            )
            assert np.allclose(
                databpy.named_attribute(obj, "x"), traj.atoms.positions[:, 0]
            )
            # a calculation that doesn't update keeps the values it has now
            assert np.array_equal(
                databpy.named_attribute(obj, "frame_number"), frame_number
            )
            # attributes have the type they have on the molecule
            for name in ["near", "first", "x", "frame_number", "sec_struct"]:
                assert (
                    _mesh(obj).attributes[name].data_type
                    == _mesh(traj.object).attributes[name].data_type
                )

    def test_frames_to_collection_trr_gaps(self, tmp_path):
        # velocities on frames 1 and 3, forces on frame 2, neither on frame 0
        u = self._write_trr(tmp_path / "gaps.trr", (1, 3), (2,))
        reference = mda.Universe(
            data_dir / "md_ppr/box.gro", str(tmp_path / "gaps.trr")
        )
        vel = {f: reference.trajectory[f].velocities.copy() for f in (1, 3)}
        force = reference.trajectory[2].forces.copy()

        traj = mn.entities.Molecule(u, name="TestFramesGaps")
        # baking doesn't depend on which frames have been played back
        frames = traj.frames_to_collection()
        objects = [frames.objects[f"{traj.name}_frame_{f:04d}"] for f in range(5)]
        assert "velocity" not in _mesh(objects[0]).attributes
        assert "force" not in _mesh(objects[1]).attributes
        # frames without velocities or forces keep those of earlier frames
        for frame, shown in {1: 1, 2: 1, 3: 3, 4: 3}.items():
            assert np.allclose(
                databpy.named_attribute(objects[frame], "velocity"),
                vel[shown] * traj.world_scale,
            )
        for frame in (2, 3, 4):
            assert np.allclose(databpy.named_attribute(objects[frame], "force"), force)

    def test_attributes_added(self, universe):
        traj = mn.entities.Molecule(universe)
        attributes = traj.list_attributes()
        # check if all attributes are added.

        attribute_added = [
            "vdw_radii",
            "b_factor",
            "atomic_number",
            "res_id",
            "res_name",
            # "chain_id",
            "atom_types",
            "atom_name",
            "position",
            "is_backbone",
            "is_alpha_carbon",
            "is_nucleic",
            "is_peptide",
        ]
        for att in attribute_added:
            assert att in attributes
        # the structure has no solvent, and boolean attributes that are all False
        # are not stored (#1305)
        assert "is_solvent" not in attributes

    def test_trajectory_update(self, snapshot, universe):
        traj = mn.entities.Molecule(universe, name="TestTrajectoryUpdate")
        print(f"{scene().frame_current=}")
        print(f"{list(bpy.app.handlers.frame_change_pre)=}")
        scene().frame_set(0)
        pos_a = traj.position
        assert snapshot == pos_a
        scene().frame_set(3)
        pos_b = traj.position
        print(f"{get_session().entities.keys()=}")
        [
            print("\n\n{}: {}".format(v._object_name, v.uuid))
            for v in get_session().entities.values()
        ]
        [print("{}: {}".format(obj, object_uuid(obj))) for obj in bpy.data.objects]
        print(f"{get_session().entities.values()=}")
        assert not np.allclose(pos_a, pos_b)
        assert snapshot == pos_b

    @pytest.mark.parametrize("offset", [-2, 2])
    def test_trajectory_offset(self, universe, offset: bool):
        traj = mn.entities.Molecule(universe)
        scene().frame_set(0)
        pos_0 = traj.position

        # if the offset is negative, the positions of the starting frame 0 will change.
        # if the offset is positive, then all of the frames up till the offset frame
        # will remain the same
        traj.offset = offset
        if offset < 0:
            assert not np.allclose(pos_0, traj.position)
        else:
            assert np.allclose(pos_0, traj.position)
            scene().frame_set(4)
            assert not np.allclose(pos_0, traj.position)

        # after resetting the offset to 0, it should be the same as the initial positions
        scene().frame_set(0)
        traj.offset = 0
        assert np.allclose(pos_0, traj.position)

    @pytest.mark.parametrize("interpolate", [True, False])
    def test_subframes(self, universe, interpolate: bool):
        traj = mn.entities.Molecule(universe)
        scene().frame_set(0)
        traj.subframes = 0
        traj.interpolate = interpolate
        verts_a = traj.position

        scene().frame_set(1)
        verts_b = traj.position

        # should be different because we have changed the frame
        assert not np.allclose(verts_a, verts_b)

        for subframes in [1, 2, 3, 4]:
            scene().frame_set(0)
            frame = 1
            fraction = frame % (subframes + 1) / (subframes + 1)
            traj.subframes = subframes

            scene().frame_set(frame)
            verts_c = traj.named_attribute("position")

            if interpolate:
                # now using subframes and having interpolate=True there should be a difference
                assert not np.allclose(verts_b, verts_c)
                assert np.allclose(verts_c, databpy.lerp(verts_a, verts_b, t=fraction))
            else:
                # without using interopolation, the subframes means it should default back
                # to the previous best selected frame
                assert np.allclose(verts_a, verts_c)

    def test_correct_periodic(
        self,
        snapshot_custom: NumpySnapshotExtension,
        univ_across_boundary,
    ):
        traj = mn.entities.Molecule(univ_across_boundary)
        traj.subframes = 5
        scene().frame_set(2)
        pos_a = traj.position
        traj.correct_periodic = True
        pos_b = traj.position

        assert not np.allclose(pos_a, pos_b)
        assert snapshot_custom == pos_a
        traj.correct_periodic = False

    def test_correct_periodic_no_drift(self, univ_across_boundary):
        # the correction must only bridge the interpolation to the nearest
        # periodic image: on exact frame ticks the wrapped trajectory positions
        # are shown as-is. It used to mutate the cached positions, so each
        # frame was corrected against the previous already-shifted frame and
        # the trajectory unwrapped further out on every boundary crossing
        traj = mn.entities.Molecule(univ_across_boundary)
        traj.subframes = 3
        traj.interpolate = True
        traj.correct_periodic = True

        n_frames = traj.universe.trajectory.n_frames
        # walk the timeline through the subframes, as playback does
        for scene_frame in range((n_frames - 1) * 4 + 1):
            scene().frame_set(scene_frame)
            if scene_frame % 4 == 0:
                shown = traj.position.copy()
                raw = traj.frame_manager._position_at_frame(scene_frame // 4)
                assert np.allclose(shown, raw)
        traj.correct_periodic = False

    def test_correct_periodic_interpolates_averaged_frames(self, univ_across_boundary):
        # subframes between averaged frames must also bridge to the nearest
        # periodic image — the correction used to be skipped when averaging,
        # so a crossing atom swept across the whole box over the subframes
        traj = mn.entities.Molecule(univ_across_boundary)
        traj.subframes = 3
        traj.interpolate = True
        traj.average = 1
        traj.correct_periodic = True

        # within a segment each subframe step is a quarter of the (corrected)
        # frame-to-frame motion, far below the ~quarter-box sweeps of an
        # uncorrected crossing; steps onto exact ticks are skipped, as that is
        # where atoms legitimately wrap to the other side of the box
        dimensions = traj.universe.dimensions[:3] * traj.world_scale
        previous = None
        for scene_frame in range(4, 4 * 7 + 1):
            scene().frame_set(scene_frame)
            position = np.asarray(traj.position).copy()
            if previous is not None and scene_frame % 4 != 0:
                step = np.abs(position - previous)
                assert (step < dimensions * 0.2).all()
            previous = position
        traj.average = 0
        traj.correct_periodic = False

    def test_position_at_frame(self, universe):
        traj = mn.entities.Molecule(universe)
        assert not np.allclose(
            traj.frame_manager._position_at_frame(1),
            traj.frame_manager._position_at_frame(3),
        )

    @pytest.mark.parametrize(
        "correct,subframes,interpolate",
        list(itertools.product([True, False], [0, 1, 2, 3], [True, False])),
    )
    def test_mean_position(
        self, snapshot, subframes: int, correct: bool, interpolate: bool, universe
    ):
        traj = mn.entities.Molecule(universe)
        traj.correct_periodic = correct
        traj.subframes = subframes
        traj.interpolate = interpolate
        traj.subframes = 0
        traj.frame = 1
        pos_1 = traj.position
        assert np.allclose(traj.frame_manager.position_cache_mean(1), pos_1)
        traj.average = 1
        assert not np.allclose(
            traj.frame_manager.position_cache_mean(1),
            pos_1,
        )

    def test_manual_frame_raw(self, universe):
        # with no subframes or averaging, the manual frame is the universe frame
        traj = mn.entities.Molecule(universe)
        traj.update_with_scene = False
        traj.frame = 3
        assert np.allclose(traj.position, traj.frame_manager._position_at_frame(3))

    @pytest.mark.parametrize("interpolate", [True, False])
    @pytest.mark.parametrize("subframes", [1, 2, 4])
    def test_manual_frame_ignores_subframes(
        self, universe, subframes: int, interpolate: bool
    ):
        # subframes place the trajectory on the timeline, which has no meaning for
        # a manually chosen frame: its fraction sets the interpolation instead
        traj = mn.entities.Molecule(universe)
        traj.update_with_scene = False
        traj.interpolate = interpolate
        traj.frame = 1.5
        expected = traj.position
        traj.subframes = subframes
        assert np.allclose(traj.position, expected)
        traj.frame = 2
        assert traj._uframe == 2
        assert np.allclose(traj.position, traj.frame_manager._position_at_frame(2))

    def test_manual_frame_average(self, universe):
        traj = mn.entities.Molecule(universe)
        traj.update_with_scene = False
        traj.frame = 1
        pos_1 = traj.position
        traj.average = 1
        expected = np.mean(
            [traj.frame_manager._position_at_frame(f) for f in [0, 1, 2]], axis=0
        )
        assert not np.allclose(traj.position, pos_1)
        assert np.allclose(traj.position, expected)

    def test_manual_frame_offset_ignored(self, universe):
        # the offset shifts where playback starts on the timeline, which has no
        # meaning for a manually chosen frame
        traj = mn.entities.Molecule(universe)
        traj.update_with_scene = False
        traj.frame = 2
        pos_2 = traj.position
        traj.offset = 1
        assert np.allclose(traj.position, pos_2)

    def test_manual_frame_clamp(self, universe):
        # the manual frame clamps to the last frame of the trajectory, whatever
        # the subframes
        traj = mn.entities.Molecule(universe)
        traj.update_with_scene = False
        n_frames = universe.trajectory.n_frames
        traj.frame = 100
        assert traj.frame == n_frames - 1
        traj.subframes = 2
        traj.frame = 100
        assert traj.frame == n_frames - 1
        assert np.allclose(
            traj.position, traj.frame_manager._position_at_frame(n_frames - 1)
        )

    @pytest.mark.parametrize("frame, t", [(1.25, 0.25), (1.5, 0.5), (1.75, 0.75)])
    def test_manual_frame_fractional(self, universe, frame: float, t: float):
        # a fractional frame interpolates without needing subframes
        traj = mn.entities.Molecule(universe)
        traj.update_with_scene = False
        traj.subframes = 0
        traj.frame = frame
        assert traj.frame == frame
        pos_a = traj.frame_manager._position_at_frame(1)
        pos_b = traj.frame_manager._position_at_frame(2)
        assert np.allclose(traj.position, databpy.lerp(pos_a, pos_b, t=t))

    def test_manual_frame_fractional_no_interpolate(self, universe):
        traj = mn.entities.Molecule(universe)
        traj.update_with_scene = False
        traj.interpolate = False
        traj.frame = 1.75
        assert np.allclose(traj.position, traj.frame_manager._position_at_frame(1))

    def test_manual_frame_fractional_clamp(self, universe):
        traj = mn.entities.Molecule(universe)
        traj.update_with_scene = False
        last_frame = universe.trajectory.n_frames - 1
        traj.frame = last_frame + 0.5
        assert traj.frame == last_frame
        assert np.allclose(
            traj.position, traj.frame_manager._position_at_frame(last_frame)
        )

    @pytest.mark.parametrize("offset", [1, 2, 3, -1])
    def test_offset_subframes_interpolation(self, universe, offset: int):
        # playback with an offset is the same playback, moved along the timeline
        traj = mn.entities.Molecule(universe)
        traj.subframes = 1
        expected = [traj.frame_manager.get_positions_at_frame(f) for f in range(6)]
        traj.offset = offset
        for frame, position in enumerate(expected):
            assert np.allclose(
                traj.frame_manager.get_positions_at_frame(frame + offset), position
            )

    @pytest.mark.parametrize(
        "subframes, offset, frame, expected",
        [
            (1, 0, 3, 1.5),
            (3, 0, 5, 1.25),
            (1, 1, 4, 1.5),
            (1, 0, 4, 2.0),
            (0, 0, 2, 2.0),
        ],
    )
    def test_interpolated_uframe(
        self, universe, subframes: int, offset: int, frame: int, expected: float
    ):
        traj = mn.entities.Molecule(universe)
        traj.subframes = subframes
        traj.offset = offset
        assert traj.frame_manager.interpolated_uframe(frame) == expected

    def test_interpolated_uframe_no_interpolate(self, universe):
        traj = mn.entities.Molecule(universe)
        traj.subframes = 1
        traj.interpolate = False
        assert traj.frame_manager.interpolated_uframe(3) == 1

    def test_interpolated_uframe_trajectory_end(self, universe):
        # there is no next frame to be part way towards at the end
        traj = mn.entities.Molecule(universe)
        traj.subframes = 1
        last_frame = universe.trajectory.n_frames - 1
        scene_frame = last_frame * 2 + 1
        assert traj.frame_manager.interpolated_uframe(scene_frame) == last_frame

    def test_offset_subframes_before_start(self, universe):
        # frames before playback starts hold the first frame of the trajectory
        traj = mn.entities.Molecule(universe)
        traj.subframes = 1
        traj.offset = 3
        assert np.allclose(
            traj.frame_manager.get_positions_at_frame(0),
            traj.frame_manager._position_at_frame(0),
        )

    @pytest.mark.parametrize("frame", [1.5, 2.25])
    def test_interpolating_leaves_universe_on_frame(self, universe, frame: float):
        # reading ahead to interpolate must not leave the universe on a later
        # frame, as everything else that updates on the frame reads from it
        traj = mn.entities.Molecule(universe)
        traj.update_with_scene = False
        traj.frame = frame
        assert traj._uframe == int(frame)

    @pytest.mark.parametrize("subframes, frame", [(1, 3), (2, 4)])
    def test_interpolating_subframes_leaves_universe_on_frame(
        self, universe, subframes: int, frame: int
    ):
        traj = mn.entities.Molecule(universe)
        traj.subframes = subframes
        traj.frame_manager.get_positions_at_frame(frame)
        assert traj._uframe == frame // (subframes + 1)

    def test_interpolated_selection_matches_frame(self, universe):
        traj = mn.entities.Molecule(universe)
        traj.update_with_scene = False
        traj.selections.from_string("around 3.5 protein", name="near")
        traj.frame = 1
        near_1 = traj.named_attribute("near")
        traj.frame = 3
        assert not np.array_equal(traj.named_attribute("near"), near_1)
        traj.frame = 1.5
        assert np.array_equal(traj.named_attribute("near"), near_1)

    @pytest.mark.parametrize(
        "frame, average, expected_frames",
        [
            (2, 0, [2]),  # frame 2 as it is
            (1.5, 0, [1, 2]),  # half-way between frames 1 and 2
            (2, 1, [1, 2, 3]),  # frame 2 averaged with its neighbours
        ],
    )
    def test_replaced_trajectory_not_read_from_cache(
        self, frame: float, average: int, expected_frames: list[int]
    ):
        # replacing the universe's trajectory (as `load_new` does) must not
        # leave frames of the old one in the cache, which interpolation and
        # averaging read from, and the manual frame must not be clamped to the
        # old frame count
        u = mda.Universe(data_dir / "md_ppr/box.gro")
        traj = mn.entities.Molecule(u)
        traj.update_with_scene = False
        positions = _atoms(u).positions
        old = np.stack(
            [positions + np.array([i * 10, 0, 0], dtype=np.float32) for i in range(4)]
        )
        new = np.stack(
            [positions + np.array([0, i * 10, 0], dtype=np.float32) for i in range(4)]
        )
        u.load_new(old, format=mda.coordinates.memory.MemoryReader, order="fac")
        traj.interpolate, traj.average = True, average
        traj.frame = frame
        u.load_new(new, format=mda.coordinates.memory.MemoryReader, order="fac")
        traj.frame = 0
        traj.frame = frame
        expected = new[expected_frames].mean(axis=0) * traj.world_scale
        assert np.allclose(traj.position, expected, atol=1e-5)

    def test_reset_playback_clears_cache(self, universe):
        traj = mn.entities.Molecule(universe)
        traj.update_with_scene = False
        traj.subframes, traj.interpolate = 1, True
        traj.frame = 3
        assert traj.frame_manager.caches
        traj.reset_playback()
        assert not traj.frame_manager.caches
        assert not traj.frame_manager._boxes

    def _frame_fcurve(self, traj) -> bpy.types.FCurve:
        animation = traj.object.animation_data
        channelbag = anim_utils.action_get_channelbag_for_slot(
            animation.action, animation.action_slot
        )
        assert channelbag is not None
        return channelbag.fcurves[0]

    def test_manual_frame_keyframes_not_rounded(self, universe):
        traj = mn.entities.Molecule(universe)
        traj.update_with_scene = False
        traj.frame = 0
        traj.object.keyframe_insert("mn.frame", frame=1)
        traj.frame = 3
        traj.object.keyframe_insert("mn.frame", frame=11)
        fcurve = self._frame_fcurve(traj)
        for point in fcurve.keyframe_points:
            point.interpolation = "LINEAR"

        scene().frame_set(2)
        assert traj.frame == pytest.approx(0.3)
        pos_a = traj.frame_manager._position_at_frame(0)
        pos_b = traj.frame_manager._position_at_frame(1)
        assert np.allclose(traj.position, databpy.lerp(pos_a, pos_b, t=traj.frame))

    def test_update_frame_fcurves(self, universe):
        # an F-curve keyed on an integer property rounds, as those from when the
        # manual frame was one do, until it is updated on load
        traj = mn.entities.Molecule(universe)
        traj.subframes = 0
        traj.object.keyframe_insert("mn.subframes", frame=1)
        traj.subframes = 3
        traj.object.keyframe_insert("mn.subframes", frame=11)
        fcurve = self._frame_fcurve(traj)
        for point in fcurve.keyframe_points:
            point.interpolation = "LINEAR"
        fcurve.data_path = "mn.frame"
        assert fcurve.evaluate(2) == 0

        update_frame_fcurves("")
        assert fcurve.evaluate(2) == pytest.approx(0.3)

    def test_gui_selection_add_remove(self, universe):
        traj = mn.Molecule(universe)
        assert "selection_0" not in traj.list_attributes()
        mn_ops.trajectory_selection_add()
        assert "selection_0" in traj.list_attributes()
        assert traj.selections.ui_index == 0
        mn_ops.trajectory_selection_add()
        mn_ops.trajectory_selection_add()
        assert "selection_1" in traj.list_attributes()
        assert "selection_2" in traj.list_attributes()
        traj.selections.ui_index = 1
        mn_ops.trajectory_selection_remove()
        assert "selection_1" not in traj.list_attributes()
        assert traj.selections.ui_index == 1

        traj.selections.from_string("around 3.5 protein")
        traj.set_frame(0)
        sel_0 = traj["selection_1"]
        traj.set_frame(1)
        sel_1 = traj["selection_1"]
        assert not np.array_equal(sel_0, sel_1)
        traj.selections["selection_1"].updating = False
        traj.set_frame(2)
        assert np.array_equal(sel_1, traj["selection_1"])

        with pytest.raises(ValueError):
            traj.selections.remove("non_existent_selection")
        with pytest.raises(ValueError):
            traj.selections.remove(int)  # ty: ignore[invalid-argument-type]  # a wrong type has to raise
        with pytest.raises(IndexError):
            traj.selections.remove(10)

    def test_update_selection(self, snapshot_custom, universe):
        # to API add selections we currently have to operate on the UIList rather than the
        # universe itself, which isn't great

        traj = mn.entities.Molecule(universe)
        scene().frame_set(0)
        sel = traj.selections.from_string("around 3.5 protein", name="custom_sel_1")
        scene().frame_set(2)
        sel_1 = traj.named_attribute("custom_sel_1")
        scene().frame_set(4)
        sel_2 = traj.named_attribute("custom_sel_1")
        # when we are updating, the selection around the protein will change from frame
        # to frame
        assert not np.allclose(sel_1, sel_2)

        # if we stop the selection from updating, then even when we change the frame
        # the selection will remain the same
        sel.updating = False
        scene().frame_set(100)
        assert (sel_2 == traj.named_attribute("custom_sel_1")).all()
        # if we change the selection to updating, then the selection will be updated
        # and will no longer match with what came earlier
        sel.updating = False
        assert not (sel_2 != traj.named_attribute("custom_sel_1")).all()

    def test_selection_from_atomgroup(
        self,
        universe,
    ):
        ca_ag = universe.select_atoms("name CA")
        around_protein = universe.select_atoms("around 3.5 protein", updating=True)
        traj = mn.entities.Molecule(universe)
        scene().frame_set(0)
        traj.selections.from_atomgroup(atomgroup=ca_ag, name="ca")
        traj.selections.from_atomgroup(atomgroup=around_protein, name="around_protein")
        scene().frame_set(2)
        sel_1 = traj.named_attribute("around_protein")
        scene().frame_set(4)
        sel_2 = traj.named_attribute("around_protein")
        assert not np.allclose(sel_1, sel_2)

    def test_save_persistance(
        self,
        snapshot_custom: NumpySnapshotExtension,
        tmp_path,
        session: mn.session.MNSession,
    ):
        # Load a new universe instead of a using the fixture as
        # this test modifies the filepaths in the universe
        top = data_dir / "md_ppr/box.gro"
        traj = data_dir / "md_ppr/first_5_frames.xtc"
        universe = mda.Universe(top, traj)
        traj = mn.entities.Molecule(universe)
        traj.reset_playback()
        uuid = traj.uuid
        scene().frame_set(2)

        # Add selections to test PyCapsule handling
        traj.selections.from_string("protein", name="protein_sel")
        traj.selections.from_string(
            "around 3.0 resid 1", name="dynamic_sel", updating=True
        )

        filepath = str(tmp_path / "test.blend")

        try:
            bpy.ops.wm.save_as_mainfile(filepath=filepath)
        except Exception as e:
            if "cannot pickle 'PyCapsule' object" in str(e):
                pytest.fail(f"Session save failed with PyCapsule error: {e}")
            else:
                raise

        assert os.path.exists(filepath)
        # the session is stored on the objects, not in a file next to the .blend
        assert not os.path.exists(f"{filepath}.MNSession")
        # Rewind the trajectory to force a reopen of file by the reader
        # Fails if the trajectory paths aren't converted back to abs paths
        traj.universe.trajectory.rewind()
        del traj
        bpy.ops.wm.open_mainfile(filepath=filepath)

        traj = _get_molecule(uuid)

        # Verify selections were restored
        assert "protein_sel" in traj.list_attributes()
        assert "dynamic_sel" in traj.list_attributes()

        verts_frame_0 = traj.named_attribute("position")
        scene().frame_set(3)
        verts_frame_4 = traj.named_attribute("position")

        assert snapshot_custom == verts_frame_4
        assert not np.allclose(verts_frame_0, verts_frame_4)
        # Rewind the trajectory to force a reopen of file by the reader
        # Fails if the trajectory paths aren't abs paths after load
        traj.universe.trajectory.rewind()

    def test_get_view(self, universe):
        t1 = mn.Molecule(universe)
        # Note: When a frame is not specified, whatever is the current
        # universe frame should be used. In some random test failures
        # with bpy, the frame value was 3 for both cases leading to
        # an assertion failure. It is very likely a pytest issue.
        # Explicitly start with the frame reset to 0 for the universe
        universe.trajectory[0]
        # view of resid 1 at trajectory frame 0
        # view of resid 1
        v1 = t1.get_view(selection="resid 1")
        # view of resid 1 at trajectory frame 3
        v2 = t1.get_view(selection="resid 1", frame=3)
        assert v2 != v1
        # view of resid 2
        v3 = t1.get_view(selection="resid 2")
        assert v3 != v1 and v3 != v2
        # view of whole object
        v4 = t1.get_view()
        assert v4 != v1 and v4 != v2 and v4 != v3

    def test_gh_985(self):
        # ensure that we can create a Trajectory
        # from the SMILES representation of a simple molecule
        ethanol_smiles = "CCO"
        u = mda.Universe.from_smiles(ethanol_smiles)
        mn.Molecule(u)

    def test_trajectory_pickle_no_pycapsule_error(self, universe):
        """Test that Trajectory objects can be pickled without PyCapsule errors."""
        traj = mn.entities.Molecule(universe, name="TestPickleTrajectory")

        # Add selections and calculations
        traj.selections.from_string("protein", name="protein_sel")
        traj.selections.from_string(
            "around 5.0 resid 1", name="around_sel", updating=True
        )
        traj.calculations["center_of_mass"] = dummy_calculation_for_pickle_test
        # Change frame to check frame restore
        traj._uframe = 1

        with tempfile.NamedTemporaryFile() as tmp_file:
            try:
                pickle.dump(traj, tmp_file)
                tmp_file.flush()

                tmp_file.seek(0)
                restored_traj = pickle.load(tmp_file)

                # Verify restoration
                assert restored_traj.name == "TestPickleTrajectory"
                assert hasattr(restored_traj, "universe")
                assert hasattr(restored_traj, "frame_manager")
                assert hasattr(restored_traj, "selections")
                assert hasattr(restored_traj, "annotations")
                assert hasattr(restored_traj, "calculations")

                # Verify universe restoration
                assert hasattr(restored_traj.universe, "atoms")
                assert restored_traj.universe.atoms.n_atoms == universe.atoms.n_atoms
                assert restored_traj.universe.trajectory.frame == 1

                # Verify circular references
                assert restored_traj.frame_manager.trajectory is restored_traj
                assert restored_traj.selections.trajectory is restored_traj

            except TypeError as e:
                if "cannot pickle 'PyCapsule' object" in str(e):
                    pytest.fail(f"PyCapsule pickle error not fixed: {e}")
                else:
                    raise

    def test_trajectory_pickle_deserialization_failure(self, universe):
        """Test that trajectory deserialization fails fast with clear errors when files are missing."""
        traj = mn.entities.Molecule(universe, name="TestFailedDeserialization")

        # Pickle the trajectory
        with tempfile.NamedTemporaryFile() as tmp_file:
            pickle.dump(traj, tmp_file)
            tmp_file.flush()
            tmp_file.seek(0)

            # Manually corrupt the pickled data to simulate missing/invalid file paths
            # by modifying the pickled trajectory to reference non-existent files
            pickled_data = pickle.load(tmp_file)

            # Create a new state dict with invalid file paths
            state = pickled_data.__getstate__()
            state["_universe_topology"] = "/nonexistent/path/topology.pdb"
            state["_universe_trajectory"] = "/nonexistent/path/trajectory.xtc"

            # Attempt to restore - this should raise RuntimeError, not create broken object
            new_traj = mn.entities.Molecule.__new__(mn.entities.Molecule)
            with pytest.raises(RuntimeError) as exc_info:
                new_traj.__setstate__(state)

            # Verify the error message is descriptive
            error_msg = str(exc_info.value)
            assert "Failed to restore Molecule from saved session" in error_msg
            assert "Could not recreate MDAnalysis Universe" in error_msg
            assert "/nonexistent/path/topology.pdb" in error_msg
            assert "/nonexistent/path/trajectory.xtc" in error_msg

    def test_dssp(self, snapshot, universe):
        initial_frame = universe.trajectory.frame
        t = mn.Molecule(universe).add_style("cartoon")
        # sec_struct is computed from the current frame on import, as a DSSP
        # calculation that isn't updating, so the cartoon has structure to show
        initial_sec_struct = t["sec_struct"]
        assert np.any(initial_sec_struct == 1)
        assert "sec_struct" in t.calculations
        assert not t.calculations.updating("sec_struct")
        t.set_frame(1)
        assert np.array_equal(t["sec_struct"], initial_sec_struct)
        # update dssp on every frame
        t.calculations.dssp(updating=True)
        assert t.calculations.updating("sec_struct")
        # per-frame dssp on the import frame matches the import-time result
        t.set_frame(initial_frame)
        assert np.array_equal(t["sec_struct"], initial_sec_struct)
        # default dssp is per-frame
        t.set_frame(1)
        frame_sec_struct = t["sec_struct"]
        # change dssp to none
        t.calculations.dssp().show_none()
        no_sec_struct = t["sec_struct"]
        assert not np.allclose(frame_sec_struct, no_sec_struct)
        assert snapshot == no_sec_struct
        # change dssp to sliding-window-average
        t.calculations.dssp().show_sliding_window_average(window_size=5)
        sw_sec_struct = t["sec_struct"]
        assert snapshot == sw_sec_struct
        # change dssp to trajectory-average
        t.calculations.dssp().show_trajectory_average(threshold=0.5)
        avg_sec_struct = t["sec_struct"]
        assert snapshot == avg_sec_struct
        # per-frame, sliding-window-average and trajectory-average
        # should all be different from each other
        assert not np.allclose(frame_sec_struct, sw_sec_struct)
        assert not np.allclose(sw_sec_struct, avg_sec_struct)
        # per-frame, sliding-window-average and trajectory-average
        # should all be different from none
        assert not np.allclose(no_sec_struct, frame_sec_struct)
        assert not np.allclose(no_sec_struct, sw_sec_struct)
        assert not np.allclose(no_sec_struct, avg_sec_struct)

    def test_dssp_calculations_api(self, universe):
        t = mn.Molecule(universe).add_style("cartoon")
        assert not hasattr(t, "dssp")
        # getting DSSP changes nothing that isn't given
        dssp = t.calculations.dssp()
        assert dssp.is_setup
        assert not t.calculations.updating("sec_struct")
        assert t.props.dssp.selection == "protein"
        assert t.calculations.dssp(updating=True) is dssp
        assert t.calculations.updating("sec_struct")
        t.calculations.dssp(selection="protein and resid 1-100")
        assert t.props.dssp.selection == "protein and resid 1-100"
        assert t.calculations.updating("sec_struct")
        # removing the calculation removes DSSP, and getting it sets it up again
        del t.calculations["sec_struct"]
        assert "sec_struct" not in t.calculations
        assert "sec_struct" not in t.frame_attributes
        assert not t.calculations._dssp.is_setup
        t.calculations.dssp()
        assert t.calculations.updating("sec_struct")
        assert t.frame_attributes["sec_struct"] == "CALCULATION"

    def test_frame_attribute_operators(self, universe):
        t = mn.Molecule(universe)
        t.selections.from_string("resid 1", name="first")
        t.calculations["ones"] = lambda u: np.ones(_atoms(u).n_atoms)
        scene().frame_set(1)
        sec_struct = t["sec_struct"].copy()

        # a selection is removed along with its attribute
        mn_ops.frame_attribute_remove(uuid=t.uuid, name="first")
        assert "first" not in t.frame_attributes
        assert t.selections.get("first") is None
        assert "first" not in t.list_attributes()
        # a calculation stops updating and its attribute keeps its values
        mn_ops.frame_attribute_remove(uuid=t.uuid, name="ones")
        assert "ones" not in t.calculations
        assert "ones" not in t.frame_attributes
        assert np.all(t["ones"] == 1)
        # removing DSSP's calculation removes DSSP
        mn_ops.frame_attribute_remove(uuid=t.uuid, name="sec_struct")
        assert not t.calculations._dssp.is_setup
        assert np.array_equal(t["sec_struct"], sec_struct)
        # trajectory attributes can't be removed
        with pytest.raises(RuntimeError):
            mn_ops.frame_attribute_remove(uuid=t.uuid, name="position")
        assert "position" in t.frame_attributes

        # DSSP is added from the menu, updating on every frame
        mn_ops.dssp_init(uuid=t.uuid, selection="protein")
        assert t.calculations._dssp.is_setup
        assert t.frame_attributes["sec_struct"] == "CALCULATION"
        assert t.calculations.updating("sec_struct")

    def test_frame_attributes_list_selection_add_and_filter(self, universe):
        t = mn.Molecule(universe)
        t.calculations["ones"] = lambda u: np.ones(_atoms(u).n_atoms)
        mn_props = object_props(t.object)

        # adding a selection from the list's add menu makes it the active row,
        # showing every source if the filter would hide it
        mn_props.frame_attributes_filter = "TRAJECTORY"
        mn_ops.trajectory_selection_add(uuid=t.uuid)
        assert t.frame_attributes["selection_0"] == "SELECTION"
        active = mn_props.frame_attributes[mn_props.frame_attributes_index]
        assert active.name == "selection_0"
        assert mn_props.frame_attributes_filter == "ALL"

        # the filter above the list shows only the attributes from one source
        ui_list = SimpleNamespace(
            filter_name="", bitflag_filter_item=1, use_filter_sort_alpha=False
        )

        def shown(source):
            mn_props.frame_attributes_filter = source
            flags, _ = mn.ui.panel.MN_UL_FrameAttributesList.filter_items(
                ui_list, bpy.context, mn_props, "frame_attributes"
            )
            return [
                item.name
                for item, flag in zip(mn_props.frame_attributes, flags)
                if flag
            ]

        assert shown("ALL") == list(t.frame_attributes)
        assert shown("SELECTION") == ["selection_0"]
        assert set(shown("CALCULATION")) == set(t.calculations)
        assert "ones" in shown("CALCULATION")
        assert "position" in shown("TRAJECTORY")
        assert "selection_0" not in shown("TRAJECTORY")

    def test_dssp_after_session_save(self, tmp_path):
        # reopening the file rebuilds the molecule with a new universe, and DSSP
        # reads frames through its trajectory reader
        u = mda.Universe(
            data_dir / "md_ppr/box.gro", data_dir / "md_ppr/first_5_frames.xtc"
        )
        t = mn.Molecule(u)
        t.calculations.dssp(updating=True)
        uuid = t.uuid
        blend_path = tmp_path / "test.blend"
        bpy.ops.wm.save_as_mainfile(filepath=str(blend_path))
        bpy.ops.wm.open_mainfile(filepath=str(blend_path))
        t = mn.session.get_session().get(uuid)
        assert isinstance(t, mn.Molecule)

        for frame in [2, 3]:
            scene().frame_set(frame)
            assert np.array_equal(t["sec_struct"], t.calculations._dssp.compute_frame())
        assert t.calculations._dssp._dssp_trajectory is t.universe.trajectory

    def test_dssp_not_updating(self, universe):
        t = mn.Molecule(universe).add_style("cartoon")
        initial_sec_struct = t["sec_struct"].copy()
        for frame in [1, 2]:
            t.set_frame(frame)
            assert np.array_equal(t["sec_struct"], initial_sec_struct)
        # changing what is shown recalculates straight away, without updating
        # on frame changes
        t.calculations.dssp().show_none()
        assert not t.calculations.updating("sec_struct")
        assert not np.array_equal(t["sec_struct"], initial_sec_struct)
        t.calculations.dssp().show_per_frame()
        # turning updating on updates on every frame change
        t.calculations.set_updating("sec_struct", True)
        for frame in [1, 2]:
            t.set_frame(frame)
            assert np.array_equal(
                t["sec_struct"], t.calculations.dssp().compute_frame()
            )

    def test_dssp_restored_after_pickle(self, universe):
        t = mn.Molecule(universe).add_style("cartoon")
        t.calculations.dssp(selection="protein and resid 1-100", updating=True)
        t.calculations.dssp().show_sliding_window_average(window_size=3)
        t.set_frame(2)
        expected = t["sec_struct"].copy()

        restored = pickle.loads(pickle.dumps(t))
        # the function isn't pickled, the saved settings are
        assert "sec_struct" not in restored.calculations
        restored.set_frame(1)
        restored.set_frame(2)
        assert "sec_struct" in restored.calculations
        assert restored.calculations.updating("sec_struct")
        assert restored.calculations.dssp()._display_option == "sliding-window-average"
        assert restored.calculations.dssp()._window_size == 3
        assert restored.props.dssp.selection == "protein and resid 1-100"
        assert np.array_equal(restored["sec_struct"], expected)

    def test_dssp_selection(self, universe):
        t = mn.Molecule(universe).add_style("cartoon")
        t.calculations.dssp(selection="protein and resid 1-100", updating=True)
        t.set_frame(1)
        sec_struct = t["sec_struct"]
        resids = universe.atoms.resids
        is_protein = np.isin(
            universe.atoms.indices, universe.select_atoms("protein").indices
        )
        selected = is_protein & (resids <= 100)
        # selected residues are assigned helix / sheet / loop
        assert np.all(np.isin(sec_struct[selected], [1, 2, 3]))
        assert np.any(sec_struct[selected] < 3)
        # protein residues outside the selection fall back to loop
        assert np.all(sec_struct[is_protein & ~selected] == 3)
        # non-protein atoms get no secondary structure
        assert np.all(sec_struct[~is_protein] == 0)
        # a default run assigns structure beyond the selection
        t_full = mn.Molecule(universe).add_style("cartoon")
        t_full.calculations.dssp(updating=True)
        t_full.set_frame(1)
        assert np.any(t_full["sec_struct"][is_protein & ~selected] < 3)

    def test_dssp_set_selection(self, universe):
        t = mn.Molecule(universe).add_style("cartoon")
        t.calculations.dssp(selection="protein and resid 1-100", updating=True)
        assert t.props.dssp.selection == "protein and resid 1-100"
        t.set_frame(1)
        resids = universe.atoms.resids
        is_protein = np.isin(
            universe.atoms.indices, universe.select_atoms("protein").indices
        )
        excluded = is_protein & (resids > 100)
        assert np.all(t["sec_struct"][excluded] == 3)
        # widening the selection part way through assigns structure to the rest
        t.calculations.dssp().set_selection("protein")
        assert t.props.dssp.selection == "protein"
        t.set_frame(1)
        assert np.any(t["sec_struct"][excluded] < 3)
        # a bad selection raises and leaves the previous selection working
        with pytest.raises(Exception):
            t.calculations.dssp().set_selection("protein and bogus")
        t.set_frame(2)
        assert np.any(t["sec_struct"][excluded] < 3)
        # the display option survives changing the selection
        t.calculations.dssp().show_trajectory_average(threshold=0.5)
        t.calculations.dssp().set_selection("protein and resid 1-100")
        assert t.calculations.dssp()._display_option == "trajectory-average"
        t.set_frame(1)
        assert np.all(t["sec_struct"][excluded] == 3)
        assert np.any(t["sec_struct"][is_protein & ~excluded] < 3)

    def test_dssp_failed_setup_is_added(self, universe, caplog):
        t = mn.Molecule(universe).add_style("cartoon")
        del t.calculations["sec_struct"]
        # a selection DSSP can't run on, as it lacks backbone atoms, still adds
        # the calculation from the menu and reports the error
        with pytest.raises(RuntimeError, match="DSSP failed"):
            mn_ops.dssp_init(uuid=t.uuid, selection="protein and name CA")
        assert t.calculations._dssp.is_setup
        assert t.frame_attributes["sec_struct"] == "CALCULATION"
        assert t.props.dssp.selection == "protein and name CA"
        # it fails like any calculation on frame change
        with caplog.at_level("ERROR"):
            t.set_frame(1)
        assert "Failed to update calculation 'sec_struct'" in caplog.text
        # changing to a selection that works sets it up
        mn_ops.dssp_init(uuid=t.uuid, selection="protein")
        assert t.props.dssp.selection == "protein"
        t.set_frame(2)
        assert np.any(t["sec_struct"] == 1)

    def test_reload_operator(self, universe):
        traj = mn.entities.Molecule(universe)
        traj.add_style("cartoon")
        obj_name = traj.name
        session = mn.session.get_session()
        session.entities.pop(traj.uuid)

        bpy.data.objects[obj_name].select_set(True)
        mn_ops.session_reload_item()

        assert len(session.entities) == 1

    @staticmethod
    def _universe_in_memory(velocities: bool, forces: bool) -> mda.Universe:
        # the test trajectory has neither, so give a copy of it random
        # per-frame velocities and forces in memory
        u = mda.Universe(
            data_dir / "md_ppr/box.gro", data_dir / "md_ppr/first_5_frames.xtc"
        )
        coords = np.array([ts.positions.copy() for ts in u.trajectory])
        rng = np.random.default_rng(0)
        kwargs = {}
        if velocities:
            kwargs["velocities"] = rng.normal(size=coords.shape).astype(np.float32)
        if forces:
            kwargs["forces"] = rng.normal(size=coords.shape).astype(np.float32) * 100
        u.load_new(coords, format=mda.coordinates.memory.MemoryReader, **kwargs)
        return u

    @pytest.mark.parametrize(
        "velocities,forces", [(True, True), (True, False), (False, True)]
    )
    def test_velocity_force_attributes(self, velocities: bool, forces: bool):
        traj = mn.entities.Molecule(self._universe_in_memory(velocities, forces))
        names = traj.list_attributes()
        assert ("velocity" in names) == velocities
        assert ("force" in names) == forces

        for frame in [0, 2, 4]:
            scene().frame_set(frame)
            ts = traj.universe.trajectory[frame]
            if velocities:
                assert np.allclose(
                    traj.named_attribute("velocity"), ts.velocities * traj.world_scale
                )
            if forces:
                assert np.allclose(traj.named_attribute("force"), ts.forces)

    def test_velocity_force_absent(self, universe):
        traj = mn.entities.Molecule(universe)
        scene().frame_set(1)
        names = traj.list_attributes()
        assert "velocity" not in names
        assert "force" not in names

    def test_velocity_force_subframes(self):
        traj = mn.entities.Molecule(self._universe_in_memory(True, True))
        traj.subframes = 3
        traj.interpolate = True
        u = traj.universe
        vel_a = u.trajectory[1].velocities * traj.world_scale
        force_a = u.trajectory[1].forces.copy()
        vel_b = u.trajectory[2].velocities * traj.world_scale
        force_b = u.trajectory[2].forces.copy()

        # with 3 subframes, scene frame 6 is halfway from frame 1 to frame 2
        scene().frame_set(6)
        assert np.allclose(
            traj.named_attribute("velocity"), databpy.lerp(vel_a, vel_b, t=0.5)
        )
        assert np.allclose(
            traj.named_attribute("force"), databpy.lerp(force_a, force_b, t=0.5)
        )

        # without interpolation subframes hold the previous frame's values
        traj.interpolate = False
        scene().frame_set(7)
        assert np.allclose(traj.named_attribute("velocity"), vel_a)

    def test_velocity_force_average(self):
        traj = mn.entities.Molecule(self._universe_in_memory(True, True))
        traj.average = 1
        u = traj.universe
        expected = np.mean([u.trajectory[f].velocities for f in (1, 2, 3)], axis=0)
        expected_force = np.mean([u.trajectory[f].forces for f in (1, 2, 3)], axis=0)
        scene().frame_set(2)
        assert np.allclose(
            traj.named_attribute("velocity"), expected * traj.world_scale
        )
        assert np.allclose(traj.named_attribute("force"), expected_force)

    @pytest.mark.parametrize("name", ["velocity", "force"])
    def test_velocity_force_nodes(self, name: str):
        traj = mn.entities.Molecule(self._universe_in_memory(True, True))
        scene().frame_set(2)
        with traj.tree.reset() as (atoms, join):
            node = Force().o.force if name == "force" else Velocity().o.velocity
            atoms >> SetPosition(position=node) >> join
        assert np.allclose(
            traj.named_attribute("position", evaluate=True),
            traj.named_attribute(name),
        )

    def test_force_node_fallback(self, universe):
        traj = mn.entities.Molecule(universe)
        with traj.tree.reset() as (atoms, join):
            atoms >> SetPosition(position=Force().o.force) >> join
        assert np.allclose(traj.named_attribute("position", evaluate=True), 0.0)

    def _write_trr(self, path, velocity_frames=(), force_frames=()) -> mda.Universe:
        # GROMACS writes velocities and forces at their own strides, so a TRR
        # file can have them on only some frames
        source = self._universe_in_memory(True, True)
        with mda.Writer(str(path), n_atoms=_atoms(source).n_atoms) as writer:
            for ts in source.trajectory:
                ts.has_velocities = ts.frame in velocity_frames
                ts.has_forces = ts.frame in force_frames
                writer.write(source)
        return mda.Universe(data_dir / "md_ppr/box.gro", str(path))

    def test_velocity_force_trr_gaps(self, tmp_path):
        # velocities on frames 1 and 3, forces on frame 2, neither on frame 0
        u = self._write_trr(tmp_path / "gaps.trr", (1, 3), (2,))
        reference = mda.Universe(
            data_dir / "md_ppr/box.gro", str(tmp_path / "gaps.trr")
        )
        vel = {f: reference.trajectory[f].velocities.copy() for f in (1, 3)}
        force = reference.trajectory[2].forces.copy()

        traj = mn.entities.Molecule(u)
        scene().frame_set(0)
        assert "velocity" not in traj.list_attributes()
        assert "force" not in traj.list_attributes()
        assert list(traj.frame_attributes) == ["position", "sec_struct"]

        # an attribute appears on the first frame that has it, and frames
        # without it keep the values last stored
        shown_vel = {1: 1, 2: 1, 3: 3, 4: 3, 0: 3}
        for frame in [1, 2, 3, 4, 0]:
            scene().frame_set(frame)
            assert traj._uframe == frame
            assert np.allclose(
                traj.named_attribute("velocity"),
                vel[shown_vel[frame]] * traj.world_scale,
            )
            if frame == 1:
                assert "force" not in traj.list_attributes()
            else:
                assert np.allclose(traj.named_attribute("force"), force)
        assert list(traj.frame_attributes) == [
            "position",
            "velocity",
            "force",
            "sec_struct",
        ]

        # interpolating towards a frame without velocities uses this frame's:
        # scene frame 2 is halfway from frame 1 to frame 2
        traj.subframes = 1
        traj.interpolate = True
        scene().frame_set(2)
        assert np.allclose(traj.named_attribute("velocity"), vel[1] * traj.world_scale)
        assert np.allclose(traj.named_attribute("force"), force)

    def test_velocity_force_trr_positions_only(self, tmp_path):
        traj = mn.entities.Molecule(self._write_trr(tmp_path / "x.trr"))
        scene().frame_set(1)
        assert "velocity" not in traj.list_attributes()
        assert "force" not in traj.list_attributes()

    def test_ts_data_pdb_models(self, tmp_path):
        # each model of a multi-model PDB file has its own B-factors and
        # occupancies, which MDAnalysis reads into ts.data
        source = mda.Universe(
            data_dir / "md_ppr/box.gro", data_dir / "md_ppr/first_5_frames.xtc"
        )
        atoms = _atoms(source)[:50]
        source.add_TopologyAttr("tempfactors")
        source.add_TopologyAttr("occupancies")
        path = tmp_path / "models.pdb"
        rng = np.random.default_rng(0)
        b_factors = rng.uniform(0, 100, size=(3, 50)).round(2)
        occupancies = rng.uniform(0, 1, size=(3, 50)).round(2)
        with mda.Writer(str(path), multiframe=True) as writer:
            for i, _ in enumerate(source.trajectory[:3]):
                atoms.tempfactors = b_factors[i]
                atoms.occupancies = occupancies[i]
                writer.write(atoms)

        traj = mn.entities.Molecule(mda.Universe(str(path)))
        assert list(traj.frame_attributes) == ["position", "occupancy", "b_factor"]
        for frame in range(3):
            scene().frame_set(frame)
            assert np.allclose(traj.named_attribute("b_factor"), b_factors[frame])
            assert np.allclose(traj.named_attribute("occupancy"), occupancies[frame])

        traj.subframes = 1
        traj.interpolate = True
        scene().frame_set(1)
        assert np.allclose(
            traj.named_attribute("b_factor"), b_factors[:2].mean(axis=0), atol=1e-4
        )
        assert np.allclose(
            traj.named_attribute("occupancy"),
            occupancies[:2].mean(axis=0),
            atol=1e-4,
        )

    @staticmethod
    def _write_models_pdb(path, b_factors, occupancies):
        # a multi-model PDB file of 50 atoms with these values for each model
        source = mda.Universe(
            data_dir / "md_ppr/box.gro", data_dir / "md_ppr/first_5_frames.xtc"
        )
        atoms = _atoms(source)[:50]
        source.add_TopologyAttr("tempfactors")
        source.add_TopologyAttr("occupancies")
        with mda.Writer(str(path), multiframe=True) as writer:
            for i, _ in enumerate(source.trajectory[: len(b_factors)]):
                atoms.tempfactors = b_factors[i]
                atoms.occupancies = occupancies[i]
                writer.write(atoms)

    @staticmethod
    def _assert_models_follow_frames(mol, b_factors, occupancies):
        for frame in range(len(b_factors)):
            scene().frame_set(frame)
            assert np.allclose(mol.named_attribute("b_factor"), b_factors[frame])
            assert np.allclose(mol.named_attribute("occupancy"), occupancies[frame])

    def test_ts_data_pdb_models_from_file(self, tmp_path):
        # a multi-model PDB file loaded on its own is parsed by biotite, whose
        # stack has the first model's values, and each frame carries its own
        # model's B-factors and occupancies in ts.data
        rng = np.random.default_rng(0)
        b_factors = rng.uniform(0, 100, size=(3, 50)).round(2)
        occupancies = rng.uniform(0, 1, size=(3, 50)).round(2)
        path = tmp_path / "models.pdb"
        self._write_models_pdb(path, b_factors, occupancies)

        mol = mn.Molecule.load(path)
        assert list(mol.frame_attributes) == ["position", "occupancy", "b_factor"]
        self._assert_models_follow_frames(mol, b_factors, occupancies)

        mol.subframes = 1
        mol.interpolate = True
        scene().frame_set(1)
        assert np.allclose(
            mol.named_attribute("b_factor"), b_factors[:2].mean(axis=0), atol=1e-4
        )
        assert np.allclose(
            mol.named_attribute("occupancy"), occupancies[:2].mean(axis=0), atol=1e-4
        )

        mol.subframes = 0
        mol.average = 1
        scene().frame_set(1)
        assert np.allclose(
            mol.named_attribute("b_factor"), b_factors.mean(axis=0), atol=1e-4
        )

    def test_ts_data_pdb_models_from_file_identical(self, tmp_path):
        # values that are the same in every model are not per-frame attributes
        rng = np.random.default_rng(0)
        b_factors = np.tile(rng.uniform(0, 100, size=50).round(2), (3, 1))
        occupancies = rng.uniform(0, 1, size=(3, 50)).round(2)
        path = tmp_path / "models.pdb"
        self._write_models_pdb(path, b_factors, occupancies)

        mol = mn.Molecule.load(path)
        assert "tempfactor" not in mol.universe.trajectory.ts.data
        assert list(mol.frame_attributes) == ["position", "occupancy"]
        self._assert_models_follow_frames(mol, b_factors, occupancies)

    def test_ts_data_cif_models_from_file(self, tmp_path):
        import biotite.structure.io.pdb as pdb
        import biotite.structure.io.pdbx as pdbx

        rng = np.random.default_rng(1)
        b_factors = rng.uniform(0, 100, size=(3, 50)).round(2)
        occupancies = rng.uniform(0, 1, size=(3, 50)).round(2)
        pdb_path = tmp_path / "models.pdb"
        self._write_models_pdb(pdb_path, b_factors, occupancies)
        stack = pdb.get_structure(pdb.PDBFile.read(pdb_path))
        cif = pdbx.CIFFile()
        pdbx.set_structure(cif, stack)
        # the rows of `atom_site` are the atoms of each model in turn
        atom_site = cif.block["atom_site"]
        atom_site["B_iso_or_equiv"] = b_factors.ravel()
        atom_site["occupancy"] = occupancies.ravel()
        path = tmp_path / "models.cif"
        cif.write(path)

        mol = mn.Molecule.load(path)
        assert list(mol.frame_attributes) == ["position", "occupancy", "b_factor"]
        self._assert_models_follow_frames(mol, b_factors, occupancies)

    def test_ts_data_pdb_models_from_file_session(self, tmp_path, session):
        from molecularnodes.entities.reload import reload_entity

        rng = np.random.default_rng(2)
        b_factors = rng.uniform(0, 100, size=(3, 50)).round(2)
        occupancies = rng.uniform(0, 1, size=(3, 50)).round(2)
        path = tmp_path / "models.pdb"
        self._write_models_pdb(path, b_factors, occupancies)

        mol = mn.Molecule.load(path)
        uuid = mol.uuid
        scene().frame_set(2)
        filepath = str(tmp_path / "models.blend")
        bpy.ops.wm.save_as_mainfile(filepath=filepath)
        del mol
        bpy.ops.wm.open_mainfile(filepath=filepath)

        # the universe is rebuilt from the file, with each model's values
        mol = _get_molecule(uuid)
        assert "tempfactor" in mol.universe.trajectory.ts.data
        self._assert_models_follow_frames(mol, b_factors, occupancies)

        # as is an entity reloaded from its object
        obj = mol.object
        mn.session.get_session().remove_entity(uuid)
        mol = reload_entity(obj)
        self._assert_models_follow_frames(mol, b_factors, occupancies)

    def test_ts_data_lammps_dump(self, tmp_path):
        # extra columns of a LAMMPS dump are read into ts.data, and `q` updates
        # the charges
        charges = np.array([[0.1, -0.2, 0.3, -0.4], [0.5, -0.6, 0.7, -0.8]])
        lines = []
        for step, q in enumerate(charges):
            lines += [
                "ITEM: TIMESTEP",
                str(step),
                "ITEM: NUMBER OF ATOMS",
                "4",
                "ITEM: BOX BOUNDS pp pp pp",
                "0 10",
                "0 10",
                "0 10",
                "ITEM: ATOMS id type x y z q",
            ]
            lines += [f"{i + 1} 1 {i + step} 1.0 1.0 {q[i]}" for i in range(4)]
        path = tmp_path / "charges.lammpsdump"
        path.write_text("\n".join(lines) + "\n")

        u = mda.Universe(str(path), format="LAMMPSDUMP", additional_columns=["q"])
        traj = mn.entities.Molecule(u)
        for frame in range(2):
            scene().frame_set(frame)
            assert np.allclose(traj.named_attribute("charge"), charges[frame])
        assert "q" not in traj.list_attributes()

    def test_ts_data_integer_not_interpolated(self):
        # per-atom integer values hold the current frame's values on subframes
        # a file reader, as the MemoryReader applies transformations once up front
        u = mda.Universe(
            data_dir / "md_ppr/box.gro", data_dir / "md_ppr/first_5_frames.xtc"
        )
        n_atoms = _atoms(u).n_atoms

        def add_flag(ts):
            ts.data["flag"] = np.full(n_atoms, ts.frame * 10, dtype=np.int32)
            return ts

        u.trajectory.add_transformations(add_flag)
        traj = mn.entities.Molecule(u)
        traj.subframes = 1
        traj.interpolate = True
        # scene frame 3 is halfway from frame 1 (10) to frame 2 (20)
        scene().frame_set(3)
        assert np.all(traj.named_attribute("flag") == 10)
        scene().frame_set(4)
        assert np.all(traj.named_attribute("flag") == 20)

    def test_frame_attributes_xtc(self, universe):
        traj = mn.entities.Molecule(universe)
        scene().frame_set(1)
        # DSSP's calculation is listed, not updating, as the file has no
        # secondary structure
        assert traj.frame_attributes == {
            "position": "TRAJECTORY",
            "sec_struct": "CALCULATION",
        }
        assert not traj.calculations.updating("sec_struct")

    def test_frame_attributes_single_frame(self, universe_with_bonds):
        traj = mn.entities.Molecule(universe_with_bonds)
        assert list(traj.frame_attributes) == []
        # a single structure lists its selections, but no trajectory attributes
        traj.selections.from_string("resid 1", name="first")
        assert traj.frame_attributes == {"first": "SELECTION"}

    def test_frame_attributes_sources(self, universe):
        traj = mn.entities.Molecule(universe)
        traj.selections.from_string("around 5 resid 1", name="near")
        traj.selections.from_atomgroup(universe.atoms[:10], name="first")
        traj.calculations["com_x"] = lambda u: np.full(
            _atoms(u).n_atoms, _atoms(u).center_of_mass()[0]
        )
        scene().frame_set(1)
        assert traj.frame_attributes == {
            "position": "TRAJECTORY",
            "near": "SELECTION",
            "first": "SELECTION",
            "sec_struct": "CALCULATION",
            "com_x": "CALCULATION",
        }
        # the same record is on the object, for the panel and saved files
        items = object_props(traj.object).frame_attributes
        assert [(i.name, i.source) for i in items] == list(
            traj.frame_attributes.items()
        )

        # every source is written on frame changes
        for frame in [2, 3]:
            scene().frame_set(frame)
            u = traj.universe
            assert np.allclose(
                traj.named_attribute("com_x"), _atoms(u).center_of_mass()[0]
            )
            near = u.select_atoms("around 5 resid 1")
            assert np.array_equal(
                np.flatnonzero(traj.named_attribute("near")), near.indices
            )

        # removing a selection or a calculation removes it from the record
        traj.selections.remove("near")
        assert "near" not in traj.frame_attributes
        del traj.calculations["com_x"]
        scene().frame_set(4)
        assert traj.frame_attributes == {
            "position": "TRAJECTORY",
            "first": "SELECTION",
            "sec_struct": "CALCULATION",
        }

    def test_frame_attributes_failing_calculation(self, universe):
        def fails(u):
            raise ValueError("no")

        traj = mn.entities.Molecule(universe)
        traj.calculations["fails"] = fails
        traj.calculations["ones"] = lambda u: np.ones(_atoms(u).n_atoms)
        traj.selections.from_string("around 5 resid 1", name="near")
        scene().frame_set(2)
        assert np.all(traj.named_attribute("ones") == 1)
        near = traj.universe.select_atoms("around 5 resid 1")
        assert np.array_equal(
            np.flatnonzero(traj.named_attribute("near")), near.indices
        )
        assert "fails" not in traj.list_attributes()

    def test_ts_data_builtin_collision(self, tmp_path):
        # a LAMMPS dump column named like a built-in attribute is stored with a
        # `ts_` prefix and leaves the built-in attribute alone
        lines = []
        for step in range(2):
            lines += [
                "ITEM: TIMESTEP",
                str(step),
                "ITEM: NUMBER OF ATOMS",
                "4",
                "ITEM: BOX BOUNDS pp pp pp",
                "0 10",
                "0 10",
                "0 10",
                "ITEM: ATOMS id type x y z mass",
            ]
            lines += [f"{i + 1} 1 {i + step} 1.0 1.0 {100 + step}" for i in range(4)]
        path = tmp_path / "mass.lammpsdump"
        path.write_text("\n".join(lines) + "\n")

        u = mda.Universe(str(path), format="LAMMPSDUMP", additional_columns=["mass"])
        traj = mn.entities.Molecule(u)
        mass = traj.named_attribute("mass").copy()
        for frame in range(2):
            scene().frame_set(frame)
            assert np.allclose(traj.named_attribute("ts_mass"), 100 + frame)
            assert np.array_equal(traj.named_attribute("mass"), mass)
        assert list(traj.frame_attributes) == ["position", "ts_mass"]


@pytest.mark.parametrize("topology", ["pent/prot_ion.tpr", "pent/TOPOL2.pdb"])
def test_martini(snapshot, topology):
    universe = mda.Universe(
        data_dir / "martini" / topology, data_dir / "martini/pent/PENT2_100frames.xtc"
    )
    traj = mn.entities.Molecule(universe)
    scene().frame_set(0)
    pos_a = traj.named_attribute("position")

    scene().frame_set(3)
    pos_b = traj.named_attribute("position")
    assert not np.allclose(pos_a, pos_b)

    for att in traj.list_attributes():
        assert snapshot == traj[att]


class TestPeriodicTriclinic:
    # a rhombic dodecahedron (xy-square) box: the c vector leans over a and b,
    # so its faces are not perpendicular to the axes
    BOX = np.array([100.0, 100.0, 100.0, 60.0, 60.0, 90.0])

    @staticmethod
    def _universe(atom_0: np.ndarray, dimensions) -> mda.Universe:
        # a real topology with atom 0 following `atom_0` (one position per
        # frame) and every other atom still, so only atom 0 can be corrected
        u = mda.Universe(data_dir / "md_ppr/box.gro")
        coords = np.repeat(_atoms(u).positions[None], len(atom_0), axis=0)
        coords[:, 0] = atom_0
        u.load_new(
            coords.astype(np.float32),
            format=mda.coordinates.memory.MemoryReader,
            dimensions=dimensions,
        )
        return u

    def _crossing(self) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        # a point just inside the slanted c face, a step that takes it out
        # through that face, and the box vector c it wraps back by
        from MDAnalysis.lib.mdamath import triclinic_vectors

        a, b, c = triclinic_vectors(self.BOX)
        start = 0.5 * a + 0.5 * b + 0.98 * c
        step = np.array([0.0, 0.0, 2.0])
        return start, step, c

    def test_interpolates_across_slanted_face(self):
        start, step, c = self._crossing()
        traj = mn.entities.Molecule(
            self._universe(np.array([start, start + step - c]), self.BOX)
        )
        traj.subframes = 1
        traj.interpolate = True

        # with 1 subframe, scene frame 1 is halfway from frame 0 to frame 1
        scene().frame_set(1)
        naive = traj.position[0].copy()
        assert np.allclose(naive, (start + 0.5 * (step - c)) * traj.world_scale)

        traj.correct_periodic = True
        corrected = traj.position[0].copy()
        assert np.allclose(corrected, (start + 0.5 * step) * traj.world_scale)
        # the other atoms do not move
        assert np.allclose(
            traj.position[1:], traj.frame_manager._position_at_frame(0)[1:]
        )
        traj.correct_periodic = False

    def test_average_across_slanted_face(self):
        start, step, c = self._crossing()
        # uneven steps, so the mean is not the middle frame's position
        frames = np.array([start - step, start, start + 2 * step - c])
        traj = mn.entities.Molecule(self._universe(frames, self.BOX))
        scene().frame_set(0)
        traj.correct_periodic = True
        traj.average = 1
        scene().frame_set(1)
        # the mean of the unwrapped path, not a point pulled across the box
        assert np.allclose(
            traj.position[0], (start + step / 3) * traj.world_scale, atol=1e-4
        )
        traj.average = 0
        traj.correct_periodic = False

    @pytest.mark.parametrize(
        "dimensions",
        [None, [0.0, 0.0, 0.0, 90.0, 90.0, 90.0], [1.0, 1.0, 1.0, 90.0, 90.0, 90.0]],
    )
    def test_no_box(self, dimensions):
        # without a usable box nothing is corrected, and nothing fails
        start, step, c = self._crossing()
        traj = mn.entities.Molecule(
            self._universe(np.array([start, start + step - c]), dimensions)
        )
        assert not traj._has_periodic_box
        traj.subframes = 1
        traj.interpolate = True
        traj.correct_periodic = True
        scene().frame_set(1)
        assert np.allclose(
            traj.position[0], (start + 0.5 * (step - c)) * traj.world_scale
        )
        traj.correct_periodic = False

    def test_orthorhombic_unchanged(self):
        # an orthorhombic trajectory interpolates exactly as with the
        # orthorhombic-only correction this replaced
        u = mda.Universe(
            data_dir / "martini/dode_membrane/topol_nowat.gro",
            data_dir / "martini/dode_membrane/traj_imaged_dt1ns_frames_1-10.xtc",
        )
        traj = mn.entities.Molecule(u)
        assert traj._has_periodic_box
        traj.subframes = 3
        traj.interpolate = True
        traj.correct_periodic = True
        for scene_frame in [5, 6, 7, 13, 14]:
            scene().frame_set(scene_frame)
            shown = np.asarray(traj.position).copy()
            uframe = scene_frame // 4
            pos_a = traj.frame_manager._position_at_frame(uframe)
            pos_b = traj.frame_manager._position_at_frame(uframe + 1)
            box = u.trajectory[uframe].dimensions[:3] * traj.world_scale
            expected = databpy.lerp(
                pos_a,
                mn.utils.correct_periodic_positions(pos_a, pos_b, box),
                t=(scene_frame % 4) / 4,
            )
            assert np.allclose(shown, expected, atol=1e-5)
        traj.correct_periodic = False
