"""S08 grouped image progress using the shared integrity lifecycle."""

from contextlib import contextmanager

from recombination.core.d3u_progress import D3UProgress
from recombination.core.pipeline_runner import Blocked, digest


class CircosProgress(D3UProgress):
    def __init__(self, context, config):
        from recombination.analysis.d3u_circos import plan, image_recipe, share_images
        self.context, self.runner, self.stage = context, context.runner, context.stage.id
        sectors, pairs, bands = plan(context, config)
        self.records = list(pairs) if sectors else []
        self.motifs, self.map_total, self.integrated_total = [], len(sectors), 0
        self.signals = {digest(signal)[:16]: signal for signal in pairs}
        self.shared_candidates = self.private_candidates = 0
        for signal in self.records:
            recipe = image_recipe(context, config, signal, pairs[signal], sectors, bands)
            if share_images(config, self.runner.root):
                self.shared_candidates += bool(self.runner.cache.candidate(recipe))
            else:
                receipt = self.runner.path("pipeline/S08/%s/units/figure-%s/complete.json" % (digest(recipe), digest(signal)[:16]))
                self.private_candidates += receipt.is_file()
        self.phase, self.done, self.integrated_done = "figures", 0, 0
        self.current, self.kind, self.detail = "", "", ""
        self.sub_done = 0
        self.patterns, self.saved_maps = set(), set()
        self.groups, self.checked, self.file_done, self.file_total = [], 0, 0, 0
        self.counts = {key: 0 for key in ("CACHE_HIT", "CACHE_MISS", "CACHE_SAVE", "UNIT_SKIP", "UNIT_START", "UNIT_DONE")}
        self.workers, self.finished_names, self.worker_plan = {}, set(), None
        self.task_status = "running"
        self.activity = "checking"

    def snapshot(self):
        return {**super().snapshot(), "task_status": self.task_status, "activity": self.activity}

    def observe(self, action, reason, extra):
        if self.kind and action in self.counts:
            self.counts[action] += 1
        if action == "PROGRESS" and self.phase != "integrity":
            if reason == "Prepared Circos sectors":
                self.sub_done = extra.get("completed") or 0
                ready = self.map_total > 0 and self.sub_done >= self.map_total
                self.activity = "rendering" if ready else "sectors"
                self.detail = "Rendering and saving Circos image" if ready else reason
            else:
                if reason.startswith("Rendering and saving"):
                    self.activity = "rendering"
                elif reason.startswith("Checking file integrity:"):
                    self.activity = "validating"
                self.detail = reason
        return self.snapshot()

    @contextmanager
    def unit(self, context, name):
        if name == "circos-index":
            yield
            return
        self.kind, self.task_status = name, "running"
        if name.startswith("figure-"):
            self.activity = "checking"
            self.current = self.signals.get(name.split("-", 1)[1], name)
            self.sub_done, self.detail = 0, "Checking image checkpoint / preparing sectors"
            self.emit()
        elif name == "panel":
            self.activity = "panel"
            self.phase, self.current = "figure_panel", "Six-cell A4 panel"
            self.detail = "Using completed individual figures"
            self.emit("D3U_PHASE")
        else:
            self.activity = "exporting"
            self.detail = "Exporting requested JPEG format"
            self.emit()
        before = len(context.artifacts)
        yield
        self.groups.append((name, context.artifacts[before:]))
        if name.startswith("figure-"):
            self.done += 1
            self.sub_done = self.map_total
        self.task_status, self.detail = "completed", "Image checkpoint saved or validated for reuse"
        self.activity = "completed"
        self.emit("D3U_TASK" if name == "panel" else "D3U_UPDATE")
        self.kind = ""

    def registered(self, path):
        pass

    def verify(self):
        if self.groups:
            super().verify()


@contextmanager
def report_figures(context, config):
    progress, status = CircosProgress(context, config), "completed"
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
