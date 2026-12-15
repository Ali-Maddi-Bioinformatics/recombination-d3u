"""Explicit run-local or registered workspace-cache locations."""

from pathlib import Path
from recombination.core.path_utils import contained_path, to_relative
from recombination.core.shared_cache import SharedCache, reference, validate_reference


def resolve_location(value, root, cache=None):
    if reference(value):
        return (cache or SharedCache(Path(root).parent)).resolve(value)
    return contained_path(value, root)


def location_for(path, root, cache=None):
    path, root = Path(path).resolve(), Path(root).resolve()
    if path == root or root in path.parents:
        return to_relative(path, root)
    return (cache or SharedCache(root.parent)).for_path(path)


def display_location(value):
    if reference(value):
        validate_reference(value)
        return "Shared cache: " + value["artifact_id"][:12] + " / " + value["member"]
    return str(value)
