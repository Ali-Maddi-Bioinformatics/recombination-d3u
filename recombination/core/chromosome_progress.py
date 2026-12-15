"""Aggregate chromosome reporting without changing independent checkpoints."""

from contextlib import contextmanager


class ChromosomeProgress:
    def __init__(self, context, total, candidates):
        self.context, self.total, self.candidates = context, total, candidates
        self.done = 0
        self.current = None
        self.fraction = 0
        self.bases = 0
        self.counts = {"CACHE_HIT": 0, "CACHE_MISS": 0, "CACHE_SAVE": 0}

    def observe(self, action, reason, extra):
        if self.current and action in self.counts:
            self.counts[action] += 1
        if self.current and action == "PROGRESS":
            if reason.startswith("Checking file integrity:") and extra.get("total"):
                # Several files can belong to one chromosome. Only item_done
                # confirms the whole chromosome, including format validation.
                self.fraction = max(self.fraction, min(.99, extra["completed"] / extra["total"]))
            if extra.get("unit") == "bases":
                self.bases = extra.get("completed", 0)
        return {"total": self.total, "done": self.done,
                "checked": self.done + self.fraction,
                "current": self.current, "bases": self.bases,
                "candidates": self.candidates, **self.counts}

    def start_item(self, name):
        self.current, self.fraction, self.bases = name, 0, 0

    def item_done(self):
        self.done += 1
        self.current, self.fraction, self.bases = None, 0, 0
        self.context.runner.event(self.context.stage.id, "running", "BATCH_UPDATE",
                                  "Prepared selected chromosomes")

    @contextmanager
    def reporting(self):
        runner = self.context.runner
        runner.chromosome_progress = self
        status = "completed"
        try:
            runner.event(self.context.stage.id, "running", "BATCH_START",
                         "Chromosome cache preflight (candidates require validation).")
            with runner.progress_lifecycle.scope():
                yield self
        except BaseException as error:
            from recombination.core.pipeline_runner import Blocked
            status = ("interrupted" if isinstance(error, (KeyboardInterrupt, SystemExit))
                      else "blocked" if isinstance(error, Blocked) else "failed")
            raise
        finally:
            try:
                runner.event(self.context.stage.id, "running", "BATCH_END",
                             "Chromosome preparation " + status, batch_status=status)
            finally:
                runner.chromosome_progress = None
