import json
from typing import List, cast
import bpy
import numpy as np
from .scenebpy.utils import (  # noqa: F401
    _UNSET,
    Unset,
    suppress_stdout,
    temp_override_properties,
    temp_override_property,
)

_INCREASED_CLIP_END = 1e4
_DEFAULT_CAMERA_CLIP_END = 1e2
_DEFAULT_VIEWPORT_CLIP_END = 1e3


def _increase_view_distance():
    scene = bpy.context.scene
    assert scene
    if scene.camera is not None:
        camera = cast(bpy.types.Camera, scene.camera.data)
        if camera.clip_end == _DEFAULT_CAMERA_CLIP_END:
            camera.clip_end = _INCREASED_CLIP_END

    # viewport clip end is stored per 3D Viewport space, so update every
    # VIEW_3D area across all screens (covers currently inactive workspaces)
    for screen in bpy.data.screens:
        for area in screen.areas:
            if area.type != "VIEW_3D":
                continue
            for space in area.spaces:
                if space.type == "VIEW_3D":
                    space = cast(bpy.types.SpaceView3D, space)
                    if space.clip_end == _DEFAULT_VIEWPORT_CLIP_END:
                        space.clip_end = _INCREASED_CLIP_END


def fraction(x, y):
    return x % y / y


def correct_periodic_1d(
    value1: np.ndarray, value2: np.ndarray, boundary: float
) -> np.ndarray:
    # shift value2 by whole box lengths to the periodic image nearest value1.
    # A pure function of its inputs: mutating value2 in place would poison the
    # frame position cache, chaining each frame's correction onto the previous
    # already-shifted frame so positions unwrap further out every crossing
    diff = value2 - value1
    return value2 - boundary * np.round(diff / boundary)


def correct_periodic_positions(
    positions_1: np.ndarray, positions_2: np.ndarray, dimensions: np.ndarray
) -> np.ndarray:
    if not np.allclose(dimensions[3:], 90.0):
        raise ValueError(
            f"Only works with orthorhombic unitcells, and not dimensions={dimensions}"
        )
    final_positions = positions_2.copy()
    for i in range(3):
        final_positions[:, i] = correct_periodic_1d(
            positions_1[:, i], positions_2[:, i], dimensions[i]
        )
    return final_positions


def is_periodic_box(dimensions: np.ndarray | None) -> bool:
    """Whether unit cell dimensions describe a usable periodic box.

    Parameters
    ----------
    dimensions : np.ndarray or None
        Unit cell as ``[lx, ly, lz, alpha, beta, gamma]``, as returned by
        `MDAnalysis.coordinates.timestep.Timestep.dimensions`.

    Returns
    -------
    bool
        False when there is no box, when a length is not positive, when the
        angles do not form a valid cell, or for the ``[1, 1, 1, 90, 90, 90]``
        placeholder that some PDB writers use (which MDAnalysis's DSSP also
        ignores).
    """
    from MDAnalysis.lib.mdamath import triclinic_vectors

    if dimensions is None:
        return False
    dimensions = np.asarray(dimensions, dtype=np.float64)
    if dimensions.shape != (6,) or not np.all(np.isfinite(dimensions)):
        return False
    if np.any(dimensions[:3] <= 0) or np.allclose(dimensions, [1, 1, 1, 90, 90, 90]):
        return False
    # MDAnalysis returns all-zero vectors for angles that cannot form a cell
    return bool(np.any(triclinic_vectors(dimensions)))


def minimum_image_positions(
    positions_1: np.ndarray, positions_2: np.ndarray, dimensions: np.ndarray
) -> np.ndarray:
    """Shift each of positions_2 to its periodic image nearest positions_1.

    Triclinic boxes use the minimum image convention of
    `MDAnalysis.lib.distances.minimize_vectors`. Orthorhombic boxes give the
    same result with `correct_periodic_positions`, which is several times
    faster.

    Parameters
    ----------
    positions_1 : np.ndarray
        Reference positions, shape (n, 3).
    positions_2 : np.ndarray
        Positions to shift, shape (n, 3).
    dimensions : np.ndarray
        Unit cell as ``[lx, ly, lz, alpha, beta, gamma]``, with lengths in the
        same units as the positions.

    Returns
    -------
    np.ndarray
        A new array: positions_2 shifted by whole box vectors.
    """
    from MDAnalysis.lib.distances import minimize_vectors

    if np.allclose(dimensions[3:], 90.0):
        return correct_periodic_positions(positions_1, positions_2, dimensions[:3])
    vectors = positions_2 - positions_1
    # shift positions_2 rather than rebuilding it from positions_1, so atoms
    # that did not cross a boundary keep their positions (up to rounding of
    # the zero shift)
    return positions_2 + (minimize_vectors(vectors, dimensions) - vectors)


def frame_mapper(
    frame: float,
    subframes: int = 0,
    offset: int = 0,
    mapping: np.ndarray | List | None = None,
) -> int:
    # a fractional frame sits between universe frames, starting from the lower
    frame = int(max(frame - offset, 0))

    if mapping is not None:
        if isinstance(mapping, list):
            mapping = np.array(mapping)
        if not isinstance(mapping, np.ndarray):
            raise ValueError(
                "Frame mapping must be an array of values to map frames to"
            )
        # add the subframes to the frame mapping
        frame_map = np.repeat(mapping, subframes + 1)
        # get the current and next frames
        frame_a = frame_map[frame]
    else:
        frame_a = frame

        if subframes > 0:
            frame_a = int(frame / (subframes + 1))

    return frame_a


def frames_to_average(
    frame: int, upper_bound: int, average: int = 0, lower_bound: int = 0
) -> np.ndarray:
    length = average * 2 + 1
    frames = np.arange(length) + frame - average
    frames = frames[frames >= lower_bound]
    frames = frames[frames < upper_bound]
    return frames


# data types for the np.array that will store per-chain symmetry operations


def array_transforms_from_dict(transforms_dict):
    if isinstance(transforms_dict, str):
        transforms_dict = json.loads(transforms_dict.replace("nan", "0.0"))

    dtype = [
        ("assembly_id", int),
        ("sym_id", int),
        ("chain_id", "U10"),
        ("transform", float, (4, 4)),
        ("pdb_model_num", int),
    ]

    transforms = []
    for i, assembly in enumerate(transforms_dict.values()):
        for j, transform in enumerate(assembly):
            chains = transform["chain_ids"]
            arr = np.zeros((len(chains)), dtype=dtype)
            arr["assembly_id"] = i + 1
            arr["sym_id"] = j
            arr["chain_id"] = chains
            arr["transform"] = transform["matrix"]
            arr["pdb_model_num"] = transform["pdb_model_num"]
            transforms.append(arr)

    return np.hstack(transforms)
