"""Grouped S11 validation and report activity, without per-file console logs."""

from contextlib import contextmanager
from recombination.core.pipeline_runner import Blocked


class ResultProgress:
    def __init__(self, context):
        self.runner, self.stage = context.runner, context.stage.id
        self.done, self.total = 0, 0
        self.detail, self.current = "Selecting registered deliverables", "Final results"
        self.workers, self.worker_plan = {}, None
        self.counts = {k: 0 for k in ("CACHE_HIT", "CACHE_MISS", "CACHE_SAVE", "UNIT_SKIP", "UNIT_START", "UNIT_DONE")}

    def emit(self, action="D3U_TASK", **extra):
        self.runner.event(self.stage, "running", action, "Final result validation/reporting", **extra)

    def observe(self, action, reason, extra):
        if action in self.counts:
            self.counts[action] += 1
        if action == "PROGRESS":
            slot = extra.get("worker_id")
            if slot in self.workers:
                self.workers[slot].update(detail=reason, done=extra.get("completed"), total=extra.get("total"), unit=extra.get("unit"))
            else:
                self.detail = reason
            if reason in {"Validated requested deliverables", "Verified final deliverable integrity"}:
                self.done, self.total = extra.get("completed") or 0, extra.get("total") or 0
        if action in {"WORKER_FAILED", "WORKER_INTERRUPTED"} and extra.get("worker_id") in self.workers:
            self.workers[extra["worker_id"]].update(status="failed" if action == "WORKER_FAILED" else "interrupted", detail=reason)
        return {"phase": "final_results", "done": self.done, "total": self.total,
                "current": self.current, "detail": self.detail, "chromosomes": 0,
                "shared_candidates": 0, "private_candidates": 0, "worker_plan": self.worker_plan,
                "workers": [dict(w) for _, w in sorted(self.workers.items())], **self.counts}

    def prepare_workers(self, plan, total, mode):
        self.worker_plan, self.done, self.total = plan, 0, total
        self.current = "Final integrity verification" if mode == "integrity" else "File validation"
        self.workers = {slot: {"slot": slot, "file": "Waiting", "pid": None, "status": "idle",
                               "detail": "", "done": None, "total": None, "unit": None}
                        for slot in range(1, plan["active_workers"] + 1)} if plan["active_workers"] > 1 else {}

    def start_worker(self, slot, job, pid):
        self.workers[slot].update(file=job["entry"]["name"], pid=pid, status="running",
                                 detail="Checking integrity / checkpoint", done=None, total=None)
        self.emit("D3U_UPDATE")

    def finish_worker(self, slot, job):
        self.workers[slot].update(status="completed", detail="Validated checkpoint" if job["mode"] == "validation" else "Integrity verified")

    def stop_workers(self):
        for worker in self.workers.values():
            if worker["status"] == "running":
                worker.update(status="stopping", detail="Stopping; validated checkpoints are retained")
        self.emit("D3U_UPDATE")

    @contextmanager
    def unit(self, context, name):
        if not name.startswith("validate-"):
            self.workers = {}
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
        for worker in progress.workers.values():
            if worker["status"] in {"running", "stopping"}:
                worker["status"] = status
        raise
    finally:
        try:
            progress.emit("D3U_END", batch_status=status)
        finally:
            runner.d3u_progress = None
