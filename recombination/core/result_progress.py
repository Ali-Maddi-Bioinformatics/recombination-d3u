"""Grouped S11 validation and report activity, without per-file console logs."""

from contextlib import contextmanager
from recombination.core.pipeline_runner import Blocked


class ResultProgress:
    def __init__(self, context):
        self.runner, self.stage = context.runner, context.stage.id
        self.done, self.total = 0, 0
        self.detail, self.current = "Selecting registered deliverables", "Final results"
        self.counts = {k: 0 for k in ("CACHE_HIT", "CACHE_MISS", "CACHE_SAVE", "UNIT_SKIP", "UNIT_START", "UNIT_DONE")}

    def emit(self, action="D3U_TASK", **extra):
        self.runner.event(self.stage, "running", action, "Final result validation/reporting", **extra)

    def observe(self, action, reason, extra):
        if action in self.counts:
            self.counts[action] += 1
        if action == "PROGRESS":
            self.detail = reason
            if reason == "Validated requested deliverables":
                self.done, self.total = extra.get("completed") or 0, extra.get("total") or 0
        return {"phase": "final_results", "done": self.done, "total": self.total,
                "current": self.current, "detail": self.detail, "chromosomes": 0,
                "shared_candidates": 0, "private_candidates": 0, **self.counts}

    @contextmanager
    def unit(self, context, name):
        if not name.startswith("validate-"):
            self.current = {"selection": "Result index", "report": "Results guide", "publication": "Common publication"}.get(name, name)
            self.detail = "Checking checkpoint / preparing document"
            self.emit()
        yield

    def registered(self, path):
        pass


@contextmanager
def report_results(context, config):
    runner, progress, status = context.runner, ResultProgress(context), "completed"
    runner.d3u_progress = progress
    try:
        progress.emit("D3U_START")
        with runner.progress_lifecycle.scope():
            yield progress
    except BaseException as error:
        status = "interrupted" if isinstance(error, (KeyboardInterrupt, SystemExit)) else "blocked" if isinstance(error, Blocked) else "failed"
        raise
    finally:
        try:
            progress.emit("D3U_END", batch_status=status)
        finally:
            runner.d3u_progress = None
