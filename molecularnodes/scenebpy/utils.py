import io
import os
import sys
from contextlib import ExitStack
from pathlib import Path
import bpy


class Unset:
    """Sentinel for an argument that was not passed (``None`` is a meaningful value)."""

    def __repr__(self) -> str:
        return "<unset>"


_UNSET = Unset()


def find_startup(name: str) -> Path | None:
    """The startup file of an installed app template, or None if there isn't one."""
    paths = bpy.utils.app_template_paths()
    for folder in list(paths) if paths is not None else []:
        file = Path(folder) / name / "startup.blend"
        if file.is_file():
            return file
    return None


class suppress_stdout(object):
    """
    A context manager that blocks stdout for its scope, usage:
        with suppress_stdout():
            do_something()

    Suppression is skipped when the ``MN_VERBOSE`` environment variable is
    set, letting Blender's render output through for debugging.

    From: https://stackoverflow.com/a/14797594

    """

    def __init__(self, *args, **kw):
        self._suppress = not os.environ.get("MN_VERBOSE")
        if not self._suppress:
            return
        sys.stdout.flush()
        self._origstdout = sys.stdout
        try:
            stdout_fno = sys.stdout.fileno()
        except (AttributeError, io.UnsupportedOperation, ValueError):
            # sys.stdout has been replaced with a stream that has no real
            # file descriptor (e.g. ipykernel in Jupyter / Colab), but the
            # C-level stdout that Blender writes to is still fd 1
            stdout_fno = 1
        try:
            self._oldstdout_fno = os.dup(stdout_fno)
            self._devnull = os.open(os.devnull, os.O_WRONLY)
        except OSError:
            # no usable stdout fd at all; skip suppression rather than fail
            self._suppress = False

    def __enter__(self):
        if not self._suppress:
            return
        self._newstdout = os.dup(1)
        os.dup2(self._devnull, 1)
        os.close(self._devnull)
        self._fdopen_stdout = os.fdopen(self._newstdout, "w")
        sys.stdout = self._fdopen_stdout

    def __exit__(self, exc_type, exc_val, exc_tb):
        if not self._suppress:
            return
        sys.stdout = self._origstdout
        sys.stdout.flush()
        self._fdopen_stdout.close()
        os.dup2(self._oldstdout_fno, 1)
        os.close(self._oldstdout_fno)


class temp_override_property:
    """
    A context manager to temporarily override an object property

    """

    def __init__(self, obj, prop_name, value):
        self.obj = obj
        self.prop_name = prop_name
        self.value = value
        self.orig_value = _UNSET

    def __enter__(self):
        if not hasattr(self.obj, self.prop_name):
            raise ValueError(f"Property {self.prop_name} not found")
        self.orig_value = getattr(self.obj, self.prop_name)
        setattr(self.obj, self.prop_name, self.value)
        return self

    def __exit__(self, exc_type, exc_val, exc_tb):
        if self.orig_value is not _UNSET:
            setattr(self.obj, self.prop_name, self.orig_value)


def temp_override_properties(stack: ExitStack, properties: list) -> None:
    """
    Add multiple property overrides to an ExitStack

    """
    for property in properties:
        stack.enter_context(temp_override_property(*property))
