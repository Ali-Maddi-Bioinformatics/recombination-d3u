"""Relative public paths; absolute paths are confined to filesystem operations."""

import os
from pathlib import Path, PureWindowsPath


def require_relative(value):
    value = str(value).strip()
    windows = PureWindowsPath(value)
    if (not value or "://" in value or Path(value).is_absolute() or windows.drive
            or windows.root or value.startswith("~") or ":" in value or "\0" in value):
        raise ValueError("Use a relative path inside this run; absolute and drive-qualified paths are not accepted.")
    parts = value.replace("\\", "/").split("/")
    if any(part == ".." or (part not in ("", ".") and part.endswith((" ", "."))) for part in parts):
        raise ValueError("Stay inside this run folder. Parent-directory segments are not allowed; enter another path.")
    # Accept either separator in local paths, including on a Linux server.
    return Path(value.replace("\\", "/")).as_posix()


def to_relative(path, base):
    try:
        return require_relative(Path(os.path.relpath(Path(path).resolve(), Path(base).resolve())).as_posix())
    except (OSError, ValueError, RuntimeError):
        raise ValueError("The location must stay inside this run folder; enter another path.") from None


def contained_path(value, root):
    """Reject lexical traversal and resolved symlink/junction escapes."""
    value = require_relative(value)
    try:
        root = Path(root).resolve()
        target = (root / value).resolve()
    except (OSError, RuntimeError):
        raise ValueError("The path cannot be resolved inside this run; enter another path.") from None
    if target != root and root not in target.parents:
        raise ValueError("The location leaves this run folder through a filesystem link; enter another path.")
    return target


def display_path(path, base=None):
    """Never fall back to exposing an absolute path, even across Windows drives."""
    try:
        return to_relative(path, Path.cwd() if base is None else base)
    except (OSError, ValueError, RuntimeError):
        return "<path outside the relative-path base>"


def filesystem_error(error):
    """OSError strings often embed absolute filenames; expose only the reason."""
    return error.strerror or type(error).__name__
