"""Optional ANSI styling with readable plain-text question/error boundaries."""

import os
import builtins
import sys
import textwrap
from functools import lru_cache


_mode = "auto"
_styles = {"section": "1;36", "question": "1;36", "default": "36",
           "error": "1;31", "warning": "1;33", "success": "32", "answer": "92"}


def configure(mode="auto"):
    global _mode
    if mode not in ("auto", "always", "never"):
        raise ValueError("color mode must be auto, always or never")
    _mode = mode


@lru_cache(maxsize=8)
def _windows_vt(fileno):
    try:
        import ctypes
        import msvcrt
        from ctypes import wintypes
        kernel = ctypes.WinDLL("kernel32", use_last_error=True)
        kernel.GetConsoleMode.argtypes = [wintypes.HANDLE, ctypes.POINTER(wintypes.DWORD)]
        kernel.SetConsoleMode.argtypes = [wintypes.HANDLE, wintypes.DWORD]
        handle = wintypes.HANDLE(msvcrt.get_osfhandle(fileno))
        mode = wintypes.DWORD()
        if kernel.GetConsoleMode(handle, ctypes.byref(mode)):
            return bool(kernel.SetConsoleMode(handle, mode.value | 0x0004))
    except (ImportError, OSError, ValueError, AttributeError):
        pass
    return False


def color_enabled(stream):
    if _mode != "auto":
        return _mode == "always"
    if "NO_COLOR" in os.environ or os.environ.get("TERM") == "dumb":
        return False
    if not getattr(stream, "isatty", lambda: False)():
        return False
    if os.name == "nt":
        try:
            if _windows_vt(stream.fileno()):
                return True
        except (OSError, ValueError, AttributeError):
            pass
        # Some emulated terminals support ANSI but are not Windows console handles.
        return bool(os.environ.get("ANSICON") or os.environ.get("WT_SESSION") or
                    os.environ.get("TERM", "").startswith(("xterm", "screen", "vt")))
    return True


def styled(text, role, stream=None):
    stream = sys.stdout if stream is None else stream
    return "\033[%sm%s\033[0m" % (_styles[role], text) if color_enabled(stream) else text


def _live_input_supported(input_fn):
    return (input_fn is builtins.input and color_enabled(sys.stdout)
            and getattr(sys.stdout, "isatty", lambda: False)()
            and getattr(sys.stdin, "isatty", lambda: False)())


def read_input(prompt, input_fn=builtins.input):
    """Color terminal echo while typing, resetting even on Ctrl+C/EOF.

    Emulated IDE consoles may render input independently. Responses are not
    reprinted after entry; final review values retain their own styling.
    """
    if not _live_input_supported(input_fn):
        return input_fn(prompt)
    print(prompt, end="", flush=True)
    print("\033[92m", end="", flush=True)
    try:
        return input_fn("")
    finally:
        print("\033[0m", end="", flush=True)


def progress_bar(completed, total, width=16):
    """ASCII bar for known totals; never invent a percentage for unknown sizes."""
    if total is None or total <= 0:
        return "[total unknown]"
    fraction = max(0.0, min(1.0, completed / total))
    filled = int(fraction * width)
    return "[" + "#" * filled + "-" * (width - filled) + "]"


def section(title, role="section"):
    print("\n\n" + "=" * 72)
    print(styled(title, role))
    print("=" * 72)


def question(title):
    print("\n\n" + "-" * 72)
    if title:
        print(styled(title, "question") + "\n")


def error(message, *, retry=True, stream=None):
    stream = sys.stdout if stream is None else stream
    print("\n\n" + styled("!" * 72, "error", stream), file=stream)
    print(styled("[ERROR]", "error", stream), file=stream)
    print(styled(textwrap.fill(str(message), width=88, initial_indent="    ",
                               subsequent_indent="    "), "error", stream), file=stream)
    if retry:
        print("\n    Please answer the same question again.", file=stream)
    print(styled("!" * 72, "error", stream) + "\n", file=stream, flush=True)


def warning(message):
    print("\n" + styled("[WARNING]", "warning"))
    print(styled(str(message), "warning") + "\n", flush=True)
