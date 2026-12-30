"""Kept for programs written before version 1.0.0, in which a setting with two values was tested only
on request. Every such setting is tested now, and `reading` changes nothing."""

from contextlib import contextmanager


@contextmanager
def reading(names: tuple):
    """The names as they were given."""
    yield tuple(names)
