"""Throttled activity updates with explicit success/failure/interrupt endings."""

import time
from contextlib import contextmanager


class ProgressLifecycle:
    def __init__(self, emit):
        self.emit = emit
        self.entries = {}
        self.scopes = []

    def reset(self):
        self.entries.clear()
        self.scopes.clear()

    @staticmethod
    def identity(reason):
        # Existing download callbacks describe successive phases of one transfer.
        for suffix in ("Connecting to reference server", "Downloading reference", "Download complete"):
            if reason.endswith(suffix):
                return reason[:-len(suffix)] + "Reference transfer"
        return reason

    def update(self, stage, reason, completed=None, total=None, unit="", force=False):
        stamp = time.monotonic()
        if completed is None or not unit:
            self.flush()
            self.emit(stage, "running", "PROGRESS", reason, completed=completed, total=total,
                      unit=unit, elapsed_seconds=0, rate_per_second=0, remaining_seconds=None)
            return
        key = (stage, self.scopes[-1] if self.scopes else None, self.identity(reason), unit)
        entry = self.entries.get(key)
        if entry is None or entry["finished"]:
            entry = {"stage": stage, "scope": key[1], "start": stamp, "last": stamp - 3,
                     "initial": completed, "finished": False, "pending": False}
            self.entries[key] = entry
        elif (reason.endswith("Downloading reference") and
              entry["latest"]["reason"].endswith("Connecting to reference server")):
            # Start transfer timing after connection, using the offset accepted
            # by the server (which can be zero when Range was ignored).
            entry.update(start=stamp, last=stamp - 3, initial=completed)
        # Preserve *every* measurement before applying the output throttle.
        entry["latest"] = {"reason": reason, "completed": completed, "total": total, "unit": unit}
        entry["pending"] = True
        for other_key, other in list(self.entries.items()):
            if other_key != key and other["pending"]:
                self._send(other)
        if reason.endswith("Download complete"):
            # EOF establishes actual size even if Content-Length was unavailable.
            if total is None:
                entry["latest"]["total"] = completed
            self._send(entry, "completed")
        elif force or stamp - entry["last"] >= 2:
            self._send(entry)

    def _send(self, entry, status="running"):
        stamp = time.monotonic()
        latest = dict(entry["latest"])
        if status == "completed" and latest["total"] is not None:
            latest["completed"] = latest["total"]
        elapsed = stamp - entry["start"]
        done, total = latest["completed"], latest["total"]
        rate = max(0, done - entry["initial"]) / elapsed if elapsed > 0 else 0
        remaining = (round(max(0, total - done) / rate) if total and rate and status == "running"
                     else 0 if status == "completed" and total is not None else None)
        entry["last"] = stamp
        entry["pending"] = False
        entry["finished"] = status != "running"
        entry["latest"] = dict(latest)
        reason = latest.pop("reason")
        # Progress status describes an activity; it must not prematurely change
        # the parent stage's state in structured event consumers.
        self.emit(entry["stage"], "running", "PROGRESS", reason, **latest,
                  progress_status=status, elapsed_seconds=round(elapsed, 2),
                  rate_per_second=rate, remaining_seconds=remaining)

    def flush(self):
        for entry in list(self.entries.values()):
            if entry["pending"] and not entry["finished"]:
                self._send(entry)

    def finish(self, status, *, scope=None, stage=None):
        for key, entry in list(self.entries.items()):
            if ((scope is not None and entry["scope"] != scope)
                    or (stage is not None and entry["stage"] != stage)):
                continue
            if not entry["finished"]:
                self._send(entry, status)
            # Keep memory bounded by active activities, not number of files.
            del self.entries[key]

    @contextmanager
    def scope(self):
        token = object()
        self.scopes.append(token)
        try:
            yield
        except (KeyboardInterrupt, SystemExit):
            self.finish("interrupted", scope=token)
            raise
        except BaseException as error:
            from recombination.core.pipeline_runner import Blocked
            self.finish("blocked" if isinstance(error, Blocked) else "failed", scope=token)
            raise
        else:
            self.finish("completed", scope=token)
        finally:
            self.scopes.pop()
