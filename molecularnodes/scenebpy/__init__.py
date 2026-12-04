"""
Control a Blender scene from Python: engine, camera, world, compositor, rendering.

Knows nothing about molecules, and imports nothing from the rest of Molecular
Nodes, so that it can become its own package. What Molecular Nodes adds is in
``molecularnodes.scene``, which subclasses what is here.
"""

from .base import Canvas, ViewTransform
from .camera import Camera, Viewpoint
from .compositor import CompositorTree
from .engines import EEVEE, Cycles
from .recorder import FrameRecorder
from .world import WorldTree

__all__ = [
    "Canvas",
    "Camera",
    "Viewpoint",
    "CompositorTree",
    "EEVEE",
    "Cycles",
    "FrameRecorder",
    "ViewTransform",
    "WorldTree",
]
