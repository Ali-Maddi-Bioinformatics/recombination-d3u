"""M4 batch reporting, independent of scientific code and cache recipes."""

from contextlib import contextmanager

from recombination.core.pipeline_runner import Blocked, StageError, digest
from recombination.reference.reference_preparation import parent_manifest


class D3UProgress:
    def __init__(self, context, config):
        from recombination.analysis import d3u_pipeline as d3u
        self.context, self.runner, self.stage = context, context.runner, context.stage.id
        parent, filename = (("S02", "sequences.json") if self.stage == "S04"
                            else ("S04", "occurrences.json"))
        data = parent_manifest(context, parent, filename)
        self.records = data["chromosomes"]
        self.motifs = config["motifs"]
        individual, paired = d3u.groups(self.motifs)
        self.map_total, self.integrated_total = len(individual) + len(paired), len(individual) + len(paired)
        self.signals = {digest(signal)[:16]: signal for signal in individual + paired}
        settings = d3u.settings(config)
        registered = {self.runner.artifact_name(item): item["sha256"]
                      for item in self.runner.state["stages"][parent]["artifacts"]}
        self.shared_candidates = self.private_candidates = 0
        for record in self.records:
            chromosome = record["chromosome"]
            source_name = chromosome + (".fa" if self.stage == "S04" else ".csv")
            prefix = "extract-" if self.stage == "S04" else "maps-"
            recipe = {"role": "d3u-chromosome" if self.stage == "S04" else "d3u-maps",
                      "source": registered[source_name], "chromosome": chromosome, **settings}
            if context.shared_recipe is not None:
                self.shared_candidates += bool(self.runner.cache.candidate(recipe))
            else:
                receipt = self.runner.path("pipeline/%s/%s/units/%s%s/complete.json" %
                                           (self.stage, digest(recipe), prefix, chromosome))
                self.private_candidates += receipt.is_file()
        self.phase, self.done, self.integrated_done = "chromosomes", 0, 0
        self.current, self.kind, self.detail = "", "", ""
        self.sub_done = 0
        self.patterns, self.saved_maps = set(), set()
        self.groups = []
        self.checked, self.file_done, self.file_total = 0, 0, 0
        self.counts = {key: 0 for key in ("CACHE_HIT", "CACHE_MISS", "CACHE_SAVE",
                                         "UNIT_SKIP", "UNIT_START", "UNIT_DONE")}

    def emit(self, action="D3U_UPDATE", **extra):
        self.runner.event(self.stage, "running", action, "Grouped D3U progress", **extra)

    def observe(self, action, reason, extra):
        if self.kind and action in self.counts:
            self.counts[action] += 1
        if self.phase != "integrity" and action == "PROGRESS" and self.current:
            if self.kind == "extract" and reason.startswith("Scanning " + self.current + " for "):
                motif = reason.split(" for ", 1)[1].split(" ", 1)[0]
                self.detail = "%s: %s matches" % (motif, format(extra.get("completed") or 0, ","))
                if extra.get("progress_status") == "completed":
                    self.patterns.add(motif)
                    self.sub_done = len(self.patterns)
            elif reason.startswith("Reading prepared chromosome"):
                self.detail = "Reading: %s / %s bases" % (format(extra.get("completed") or 0, ","),
                                                          format(extra.get("total") or 0, ","))
            elif reason.startswith("Checking file integrity:"):
                self.detail = "Validating checkpoint before saving"
            elif "Writing" in reason or "Building" in reason:
                self.detail = "Building / writing / validating tables"
        return self.snapshot()

    def snapshot(self):
        total = len(self.records)
        if self.phase == "integrated":
            done, total = self.integrated_done, self.integrated_total
        elif self.phase == "integrity":
            done, total = self.checked, len(self.groups)
        else:
            done = self.done
        sub_total = len(self.motifs) if self.stage == "S04" else self.map_total
        return {"phase": self.phase, "done": done, "total": total,
                "current": self.current, "sub_done": self.sub_done, "sub_total": sub_total,
                "detail": self.detail, "file_done": self.file_done, "file_total": self.file_total,
                "shared_candidates": self.shared_candidates, "private_candidates": self.private_candidates,
                "chromosomes": len(self.records), **self.counts}

    @contextmanager
    def unit(self, context, name):
        kind = next((prefix for prefix in ("extract", "maps", "integrated") if name.startswith(prefix + "-")), None)
        if kind is None:
            yield
            return
        self.kind, self.current = kind, name.split("-", 1)[1]
        if kind == "integrated":
            self.current = self.signals.get(self.current, self.current)
            if self.phase != "integrated":
                self.phase = "integrated"
                self.emit("D3U_PHASE")
            self.detail = "Building integrated map"
        else:
            self.detail = "Checking checkpoint / preparing chromosome"
        self.patterns, self.saved_maps = set(), set()
        self.sub_done = 0
        self.emit()
        before = len(context.artifacts)
        yield
        artifacts = context.artifacts[before:]
        self.groups.append((name, artifacts))
        if kind == "integrated":
            self.integrated_done += 1
        else:
            self.done += 1
            self.sub_done = len(self.motifs) if kind == "extract" else self.map_total
        self.detail = "Checkpoint saved or validated for reuse"
        self.emit()
        self.kind = ""

    def registered(self, path):
        # Registration follows successful table validation/publication; this
        # counter never pretends that a half-written table is complete.
        if self.kind == "maps" and path.suffix == ".csv":
            self.saved_maps.add(path.name)
            self.sub_done = len(self.saved_maps)
            self.detail = "Registering validated maps"
            self.emit()

    def verify(self):
        self.phase, self.current, self.detail = "integrity", "", ""
        self.emit("D3U_PHASE")
        for name, artifacts in self.groups:
            self.current = name
            self.file_done, self.file_total = 0, len(artifacts)
            self.emit()
            bundles = {}
            for item in artifacts:
                if item.get("storage") == "cache":
                    key = item["artifact_id"]
                    if key not in bundles:
                        bundle = self.runner.cache.lookup(key)
                        if bundle is None:
                            raise StageError("D3U shared checkpoint failed final integrity verification.")
                        bundles[key] = {entry["name"]: entry for entry in bundle["files"]}
                    registered = bundles[key].get(item["member"])
                    if registered is None or any(registered[field] != item[field] for field in ("size", "sha256")):
                        raise StageError("D3U shared checkpoint disagrees with its registered content.")
                    path = self.runner.cache.path("artifacts/%s/data/%s" % (key, item["member"]))
                else:
                    path = self.runner.resolve_artifact(item)
                if path.stat().st_size != item["size"]:
                    raise StageError("D3U checkpoint changed before final integrity verification.")
                if item.get("storage") != "cache" and self.runner.checksum(path) != item["sha256"]:
                    raise StageError("D3U checkpoint failed final integrity verification.")
                # Cache resolution checks registered content under the existing
                # metadata/hash policy. Do not gratuitously hash huge CSVs twice.
                self.file_done += 1
                self.emit()
            self.checked += 1
            self.emit()


@contextmanager
def report_d3u(context, config):
    progress = D3UProgress(context, config)
    runner, status = context.runner, "completed"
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
