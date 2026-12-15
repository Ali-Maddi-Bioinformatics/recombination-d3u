"""Spawn-safe chromosome jobs reusing the unchanged M4 scientific kernels."""

from pathlib import Path
import os

from recombination.analysis import d3u_pipeline as d3u
from recombination.core.pipeline_runner import Runner, Stage, Context, atomic_json
from recombination.core.worker_pool import WorkerCancelled


def worker_config_path(value):
    # Keep one internal Windows path form while other workers create directories.
    # ntpath.realpath can otherwise retain \\?\ only on a not-yet-existing target.
    # All public locations are still produced by to_relative()/cache references.
    value = str(value)
    if os.name == "nt" and not value.startswith("\\\\?\\"):
        return "\\\\?\\UNC\\" + value[2:] if value.startswith("\\\\") else "\\\\?\\" + value
    return value


class WorkerRunner(Runner):
    """No run-state/event-log writes from children; only independent unit commits."""
    def __init__(self, job, emit, cancelled):
        self.emit_worker, self.cancelled = emit, cancelled
        super().__init__(worker_config_path(job["config_path"]), [], verify_inputs=job["verify_inputs"])
        self.active_stage = job["stage"]
        if job["shared_recipe"] is not None:
            self.shared_recipes[job["stage"]] = job["shared_recipe"]

    def event(self, stage, state, action, reason, **extra):
        if action != "PROGRESS":
            self.progress_lifecycle.flush()
        self.emit_worker({"action": action, "reason": reason, "state": state, **extra})

    def progress(self, *args, **kwargs):
        if self.cancelled.is_set():
            raise WorkerCancelled()
        return super().progress(*args, **kwargs)

    def artifact(self, path):
        result = super().artifact(path)
        if path.suffix == ".csv" and self.active_stage == "S05":
            self.event(self.active_stage, "running", "WORKER_MAP_REGISTERED", path.name)
        return result


def validator(job):
    record, motifs = job["record"], job["motifs"]
    if job["stage"] == "S04":
        return lambda paths: len(paths) == 1 and d3u.valid_table(paths[0], motifs, record["chromosome"], record["length"])
    count = sum(map(len, d3u.groups(motifs)))
    return lambda paths: (len(paths) == count + 1 and
                          all(d3u.valid_table(path, motifs, record["chromosome"], record["length"])
                              for path in paths if path.suffix == ".csv"))


def run_chromosome(job, emit, cancelled):
    runner = WorkerRunner(job, emit, cancelled)
    context = Context(runner, Stage(job["stage"], "Chromosome worker"), job["signature"])
    record, motifs, source = job["record"], job["motifs"], Path(job["source"])
    name = record["chromosome"]

    def produce(folder):
        if cancelled.is_set():
            raise WorkerCancelled()
        if job["stage"] == "S04":
            with runner.progress_lifecycle.scope():
                sequence = d3u.read_sequence(context, source, record)
            frame = d3u.scan_sequence(sequence, name, motifs, context.progress,
                                      activity_scope=runner.progress_lifecycle.scope,
                                      assembly=d3u.link_assembly(runner.stored))
            context.progress("Writing and validating D3U occurrences for " + name, force=True)
            frame.to_csv(folder / (name + ".csv"), index=False)
            return [name + ".csv"]
        import pandas as pd
        context.progress("Building individual/paired maps for " + name, force=True)
        frame = pd.read_csv(source)
        maps = d3u.chromosome_maps(frame, motifs, d3u.standard_name(name))
        names, counts = [], {}
        individuals, _ = d3u.groups(motifs)
        for key, table in maps.items():
            context.progress("Writing D3U map " + key, force=True)
            filename = (d3u.standard_name(name) + "_D3Us_" + key + ".csv" if key in individuals else
                        "Human_" + d3u.standard_name(name) + "_D3Us_" + key + "_Map_Result.csv")
            table.to_csv(folder / filename, index=False)
            names.append(filename)
            counts[key] = len(table)
        atomic_json(folder / "maps.json", {"counts": counts})
        return names + ["maps.json"]

    with runner.progress_lifecycle.scope():
        d3u.checkpoint(context, job["name"], job["recipe"], produce, validator(job))
    return {"artifacts": context.artifacts}
