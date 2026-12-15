"""S09 fixed-row chromosome/base progress using the existing parent console."""

from contextlib import contextmanager

from recombination.core.d3u_progress import D3UProgress
from recombination.core.pipeline_runner import Blocked, digest


class CENPBProgress(D3UProgress):
    def __init__(self, context, config):
        from recombination.analysis.cenp_b_pipeline import plan, recipe_for
        from recombination.core.d3u_execution import worker_plan
        self.context, self.runner, self.stage = context, context.runner, "S09"
        self.records = plan(context, config)
        self.lengths = {r["chromosome"]: r["length"] for r in self.records}
        self.motifs, self.map_total, self.integrated_total, self.signals = [], 0, 0, {}
        self.shared_candidates = self.private_candidates = 0
        for record in self.records:
            recipe = recipe_for(context, config, record)
            if context.shared_recipe is not None:
                self.shared_candidates += bool(self.runner.cache.candidate(recipe))
            else:
                self.private_candidates += self.runner.path("pipeline/S09/%s/units/scan-%s/complete.json" %
                    (digest(recipe), record["chromosome"])).is_file()
        self.phase, self.done, self.integrated_done = "chromosomes", 0, 0
        self.current, self.kind, self.detail = "", "", "Checking checkpoints"
        self.sub_done, self.sub_total = 0, 0
        self.groups, self.checked, self.file_done, self.file_total = [], 0, 0, 0
        self.counts = {k: 0 for k in ("CACHE_HIT", "CACHE_MISS", "CACHE_SAVE", "UNIT_SKIP", "UNIT_START", "UNIT_DONE")}
        self.workers, self.finished_names = {}, set()
        self.worker_plan = worker_plan(context, config, len(self.records))
        if self.worker_plan["active_workers"] > 1:
            self.prepare_workers(self.worker_plan["active_workers"])
        self.task_status = "running"

    def snapshot(self):
        return {**super().snapshot(), "sub_total": self.sub_total, "task_status": self.task_status}

    def observe(self, action, reason, extra):
        if action in self.counts:
            self.counts[action] += 1
        slot = extra.get("worker_id")
        worker = self.workers.get(slot)
        if action == "PROGRESS":
            target = worker if worker is not None else self.__dict__
            if reason.startswith("Scanning CENP-B "):
                target.update(sub_done=extra.get("completed") or 0, sub_total=extra.get("total") or 0,
                              detail="Scanning both strands; overlapping matches")
            elif reason.startswith("Checking file integrity:"):
                target["detail"] = "Checking file integrity"
            elif self.phase == "cenp_final":
                self.detail = "Assembling and validating both final tables"
        if worker is not None and action in {"WORKER_FAILED", "WORKER_INTERRUPTED"}:
            worker.update(status="failed" if action == "WORKER_FAILED" else "interrupted", detail=reason)
        return self.snapshot()

    def start_worker(self, slot, job, pid):
        self.workers[slot].update(chromosome=job["record"]["chromosome"], pid=pid,
            status="running", sub_done=0, sub_total=job["record"]["length"],
            detail="Checking checkpoint / scanning chromosome")
        self.emit()

    def finish_worker(self, slot, job, artifacts):
        self.groups.append((job["name"], artifacts))
        self.finished_names.add(job["name"])
        self.done += 1
        self.workers[slot].update(status="completed", sub_done=job["record"]["length"],
                                 detail="Checkpoint saved or validated for reuse")
        self.emit()

    @contextmanager
    def unit(self, context, name):
        if name == "cenp-b-index":
            yield
            return
        self.kind = name
        chromosome = name.startswith("scan-")
        if chromosome:
            self.current = name[5:]
            self.sub_done, self.sub_total = 0, self.lengths[self.current]
            self.detail = "Checking checkpoint / scanning chromosome"
            self.emit()
        else:
            self.phase, self.current = "cenp_final", "CENP-B tables"
            self.detail, self.task_status = "Assembling and validating both final tables", "running"
            self.emit("D3U_PHASE")
        before = len(context.artifacts)
        yield
        self.groups.append((name, context.artifacts[before:]))
        if chromosome:
            self.done += 1
            self.sub_done = self.sub_total
            self.detail = "Checkpoint saved or validated for reuse"
        else:
            self.task_status = "completed"
        self.emit("D3U_UPDATE" if chromosome else "D3U_TASK")
        self.kind = ""


@contextmanager
def report_candidates(context, config):
    progress, status = CENPBProgress(context, config), "completed"
    runner = context.runner
    runner.d3u_progress = progress
    try:
        progress.emit("D3U_START")
        with runner.progress_lifecycle.scope():
            yield progress
        progress.verify()
    except BaseException as error:
        status = ("interrupted" if isinstance(error, (KeyboardInterrupt, SystemExit))
                  else "blocked" if isinstance(error, Blocked) else "failed")
        progress.close_workers(status)
        raise
    finally:
        try:
            progress.task_status = status
            progress.emit("D3U_END", batch_status=status)
        finally:
            runner.d3u_progress = None
