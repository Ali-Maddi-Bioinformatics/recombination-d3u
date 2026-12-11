"""CPU availability shared by input defaults and runtime scheduling."""

import os


def cpu_capacity():
    """Available logical CPUs, respecting affinity when supported."""
    try:
        return max(1, len(os.sched_getaffinity(0)))
    except (AttributeError, OSError):
        counter = getattr(os, "process_cpu_count", os.cpu_count)
        return max(1, counter() or 1)


def default_workers():
    return max(1, cpu_capacity() - 1)
