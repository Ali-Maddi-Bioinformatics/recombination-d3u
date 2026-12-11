"""Grouped S07 progress; numeric/annotation units share one chromosome display."""

from contextlib import contextmanager

from recombination.core.d3u_progress import D3UProgress
from recombination.core.pipeline_runner import Blocked, digest


class StatisticsProgress(D3UProgress):
    def __init__(self, context, config):
        from recombination.analysis.d3u_statistics import plan, numeric_recipe, eligibility
        self.context, self.runner, self.stage = context, context.runner, context.stage.id
        self.records, signals, _, _ = plan(context, config)
        self.motifs, self.map_total, self.integrated_total = config["motifs"], len(signals), 0
        self.signals = {}
        self.shared_candidates = self.private_candidates = 0
        for record in self.records:
            recipe = numeric_recipe(context, config, record)
            if eligibility(config, self.runner.root)[1]:
                self.shared_candidates += bool(self.runner.cache.candidate(recipe))
            else:
                receipt = self.runner.path("pipeline/S07/%s/units/tests-%s/complete.json" %
                                           (digest(recipe), record["chromosome"]))
                self.private_candidates += receipt.is_file()
        self.phase, self.done, self.integrated_done = "chromosomes", 0, 0
        self.current, self.kind, self.detail = "", "", ""
        self.sub_done = 0
        self.patterns, self.saved_maps = set(), set()
        self.groups, self.checked, self.file_done, self.file_total = [], 0, 0, 0
        self.counts = {key: 0 for key in ("CACHE_HIT", "CACHE_MISS", "CACHE_SAVE", "UNIT_SKIP", "UNIT_START", "UNIT_DONE")}
        self.workers, self.finished_names, self.worker_plan = {}, set(), None
        self.task_status = "running"

    def snapshot(self):
        return {**super().snapshot(), "task_status": self.task_status}

    def observe(self, action, reason, extra):
        if self.kind and action in self.counts:
            self.counts[action] += 1
        if action == "PROGRESS" and self.phase == "chromosomes":
            if reason.startswith("Calculated Poisson pairs"):
                self.sub_done = extra.get("completed") or 0
                self.detail = "Calculating legacy Poisson tests"
            elif reason.startswith("Checking file integrity:"):
                self.detail = "Validating checkpoint"
        return self.snapshot()

    @contextmanager
    def unit(self, context, name):
        if name == "statistics-index":
            yield
            return
        chromosome = name.startswith(("tests-", "annotation-"))
        self.kind = name
        if chromosome:
            self.current = name.split("-", 1)[1]
            if name.startswith("tests-"):
                self.sub_done = 0
            self.detail = "Checking Poisson checkpoint" if name.startswith("tests-") else "Annotating peak intervals"
            self.emit()
        else:
            labels = {"summary": "Pair summaries", "bh": "Global Poisson BH correction",
                      "peaks": "Assembling annotated peaks", "significant": "Significance filter", "report": "Method report"}
            changed = self.phase != "statistics_final"
            self.phase, self.current = "statistics_final", labels.get(name, name)
            self.detail, self.task_status = "Checking checkpoint / preparing output", "running"
            self.emit("D3U_PHASE" if changed else "D3U_TASK")
        before = len(context.artifacts)
        yield
        self.groups.append((name, context.artifacts[before:]))
        if name.startswith("annotation-"):
            self.done += 1
        if chromosome:
            self.sub_done = self.map_total
            self.detail = "Checkpoint saved or validated for reuse"
            self.emit()
        else:
            self.task_status = "completed"
            self.emit("D3U_TASK")
        self.kind = ""

    def registered(self, path):
        pass


@contextmanager
def report_statistics(context, config):
    progress, status = StatisticsProgress(context, config), "completed"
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
