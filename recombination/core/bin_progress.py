"""S06 reporting using the existing grouped checkpoint/integrity lifecycle."""

from contextlib import contextmanager

from recombination.core.d3u_progress import D3UProgress
from recombination.core.pipeline_runner import Blocked, digest


class BinProgress(D3UProgress):
    def __init__(self, context, config):
        from recombination.analysis.d3u_bins import input_plan, chromosome_recipe
        self.context, self.runner, self.stage = context, context.runner, context.stage.id
        self.records, signals = input_plan(context, config)
        self.motifs = config["motifs"]
        self.map_total, self.integrated_total = len(signals), len(signals) + 1
        self.signals = {digest(signal)[:16]: signal or "All pairs" for signal in signals + [None]}
        self.shared_candidates = self.private_candidates = 0
        for record in self.records:
            recipe = chromosome_recipe(context, config, record)
            if context.shared_recipe is not None:
                self.shared_candidates += bool(self.runner.cache.candidate(recipe))
            else:
                receipt = self.runner.path("pipeline/S06/%s/units/maps-%s/complete.json" %
                                           (digest(recipe), record["chromosome"]))
                self.private_candidates += receipt.is_file()
        self.phase, self.done, self.integrated_done = "chromosomes", 0, 0
        self.current, self.kind, self.detail = "", "", ""
        self.sub_done = 0
        self.patterns, self.saved_maps = set(), set()
        self.groups, self.checked, self.file_done, self.file_total = [], 0, 0, 0
        self.counts = {key: 0 for key in ("CACHE_HIT", "CACHE_MISS", "CACHE_SAVE", "UNIT_SKIP", "UNIT_START", "UNIT_DONE")}
        self.workers, self.finished_names, self.worker_plan = {}, set(), None

    def observe(self, action, reason, extra):
        if self.kind and action in self.counts:
            self.counts[action] += 1
        if action == "PROGRESS" and self.current and self.phase != "integrity":
            if reason.startswith("Counted D3U bin signals"):
                self.sub_done = extra.get("completed") or 0
                self.detail = "Counting selected orientation pairs"
            elif reason.startswith("Checking file integrity:"):
                self.detail = "Validating checkpoint before saving"
            else:
                self.detail = reason
        return self.snapshot()

    def registered(self, path):
        # Signal counters advance after calculation, not after registering the one CSV.
        pass


@contextmanager
def report_bins(context, config):
    progress, status = BinProgress(context, config), "completed"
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
            progress.emit("D3U_END", batch_status=status)
        finally:
            runner.d3u_progress = None
