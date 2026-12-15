"""S10 grouped progress: measured counting, then sequential image tasks."""

from contextlib import contextmanager

from recombination.core.d3u_progress import D3UProgress
from recombination.core.pipeline_runner import Blocked, digest


class CENPBPlotProgress(D3UProgress):
    def __init__(self, context, config):
        from recombination.analysis.cenp_b_figures import plan, histogram_recipe, share_histograms, image_tasks
        self.context, self.runner, self.stage = context, context.runner, "S10"
        chromosomes, _, tables, assembly = plan(context, config)
        recipe = histogram_recipe(context, config, tables, assembly)
        self.shared_candidates = self.private_candidates = 0
        if share_histograms(config, self.runner.root):
            self.shared_candidates = int(bool(self.runner.cache.candidate(recipe)))
        else:
            self.private_candidates = int(self.runner.path("pipeline/S10/%s/units/histograms/complete.json" % digest(recipe)).is_file())
        self.records = image_tasks(chromosomes)
        self.image_total = len(self.records) * (1 + int("jpg" in config["outputs"]["formats"]))
        self.site_total, self.site_done = sum(c.total_sites for c in chromosomes.values()), 0
        self.phase, self.done, self.current, self.kind = "cenp_histograms", 0, "Histograms", ""
        self.detail, self.task_status = "Checking histogram checkpoint", "running"
        self.groups, self.checked, self.file_done, self.file_total = [], 0, 0, 0
        self.counts = {k: 0 for k in ("CACHE_HIT", "CACHE_MISS", "CACHE_SAVE", "UNIT_SKIP", "UNIT_START", "UNIT_DONE")}

    def snapshot(self):
        done, total = self.done, self.image_total
        if self.phase == "cenp_histograms":
            done, total = self.site_done, self.site_total
        elif self.phase == "integrity":
            done, total = self.checked, len(self.groups)
        return {"phase": self.phase, "done": done, "total": total, "current": self.current,
                "detail": self.detail, "task_status": self.task_status,
                "file_done": self.file_done, "file_total": self.file_total,
                "shared_candidates": self.shared_candidates, "private_candidates": self.private_candidates,
                "chromosomes": 1, "preflight_label": "histogram", **self.counts}

    def observe(self, action, reason, extra):
        if self.kind and action in self.counts:
            self.counts[action] += 1
        if action == "PROGRESS" and self.phase != "integrity":
            if reason == "Counted CENP-B sites":
                self.site_done = extra.get("completed") or 0
                self.detail = "Counting saved S09 occurrences into genomic bins"
            else:
                self.detail = reason
        return self.snapshot()

    @contextmanager
    def unit(self, context, name):
        if name == "cenp-b-figure-index":
            yield
            return
        self.kind, self.task_status = name, "running"
        if name != "histograms":
            changed = self.phase != "cenp_images"
            self.phase, self.current = "cenp_images", name
            self.detail = "Checking image checkpoint / preparing figure"
            self.emit("D3U_PHASE" if changed else "D3U_TASK")
        before = len(context.artifacts)
        yield
        self.groups.append((name, context.artifacts[before:]))
        if name == "histograms":
            self.site_done = self.site_total
        else:
            self.done += 1
        self.task_status, self.detail = "completed", "Checkpoint saved or validated for reuse"
        self.emit("D3U_TASK")
        self.kind = ""

    def registered(self, path):
        pass


@contextmanager
def report_figures(context, config):
    progress, status = CENPBPlotProgress(context, config), "completed"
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
        raise
    finally:
        try:
            progress.task_status = status
            progress.emit("D3U_END", batch_status=status)
        finally:
            runner.d3u_progress = None
