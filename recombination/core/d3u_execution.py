"""Parallel scheduling outside scientific fingerprints and output ordering."""

import os

from recombination.analysis import d3u_pipeline as d3u
from recombination.analysis.d3u_workers import run_chromosome
from recombination.config.run_config import execution_settings, validate_motifs
from recombination.core.artifact_refs import resolve_location
from recombination.core.pipeline_runner import StageError, digest
from recombination.core.path_utils import contained_path
from recombination.core.worker_pool import run_jobs
from recombination.reference.reference_preparation import parent_manifest


def cpu_capacity():
    try:
        return max(1, len(os.sched_getaffinity(0)))
    except (AttributeError, OSError):
        return max(1, os.cpu_count() or 1)


def worker_plan(context, config, total):
    options = execution_settings(config, context.runner.execution_overrides)
    requested = min(options["max_workers"], options["stage_workers"].get(context.stage.id, options["max_workers"]))
    cpus = cpu_capacity()
    return {"cpu_count": cpus, "configured_workers": requested, "active_workers": min(requested, cpus, total)}


def execute_d3u(context, config, handler):
    parent, index = (("S02", "sequences.json") if context.stage.id == "S04" else ("S04", "occurrences.json"))
    records = parent_manifest(context, parent, index)["chromosomes"]
    plan = worker_plan(context, config, len(records))
    cpus, requested, workers = plan["cpu_count"], plan["configured_workers"], plan["active_workers"]
    reporter = getattr(context.runner, "d3u_progress", None)
    context.runner.event(context.stage.id, "running", "WORKER_PLAN", "CPU logical: %d; configured limit: %d; active workers: %d" %
                         (cpus, requested, workers), cpu_count=cpus, configured_workers=requested, active_workers=workers)
    if workers <= 1:
        handler(context, config)
        return
    artifacts = {context.runner.artifact_name(item): item["sha256"]
                 for item in context.runner.state["stages"][parent]["artifacts"]}
    motifs, jobs = validate_motifs(config["motifs"]), []
    for record in records:
        name = record["chromosome"]
        location = record["path"] if context.stage.id == "S04" else record["table"]
        source = resolve_location(location, context.runner.root, context.runner.cache)
        prefix, role, suffix = (("extract-", "d3u-chromosome", ".fa") if context.stage.id == "S04" else
                                ("maps-", "d3u-maps", ".csv"))
        recipe = {"role": role, "source": artifacts[name + suffix], "chromosome": name, **d3u.settings(config)}
        jobs.append({"name": prefix + name, "stage": context.stage.id, "record": record, "source": str(source),
                     "recipe": recipe, "motifs": motifs, "config_path": str(context.runner.config_path),
                     "signature": context.signature, "shared_recipe": context.shared_recipe,
                     "verify_inputs": context.runner.verify_inputs})

    def started(slot, job, pid):
        if reporter:
            reporter.start_worker(slot, job, pid)

    def event(slot, job, message):
        values = {key: value for key, value in message.items() if key not in ("action", "reason", "state")}
        context.runner.event(context.stage.id, "running", message["action"], message["reason"],
                             worker_id=slot, chromosome=job["record"]["chromosome"], **values)

    def completed(slot, job, result):
        runner, signature = context.runner, digest(job["recipe"])
        if context.shared_recipe is not None:
            key = runner.cache.key(job["recipe"])
            bundle = runner.cache.lookup(key)
            if bundle is None:
                raise StageError("Completed worker cache bundle is missing or invalid.")
            artifacts = [{"storage": "cache", "artifact_id": key, "member": item["name"],
                          "size": item["size"], "sha256": item["sha256"]} for item in bundle["files"]]
            paths = [runner.cache.path("artifacts/%s/data/%s" % (key, item["member"])) for item in artifacts]
        else:
            receipt = runner.receipt(runner.path("pipeline/%s/%s/units/%s/complete.json" %
                                                (job["stage"], signature, job["name"])), signature)
            if receipt is None:
                raise StageError("Completed worker checkpoint is missing or invalid.")
            artifacts = receipt["artifacts"]
            paths = [contained_path(item["path"], runner.root) for item in artifacts]
        if result.get("artifacts") != artifacts:
            raise StageError("Worker result disagrees with its validated checkpoint.")
        runner.prepared_units[(job["stage"], signature, job["name"])] = (paths, artifacts)
        if reporter:
            reporter.finish_worker(slot, job, artifacts)

    def stopped():
        if reporter:
            reporter.stop_workers()
    run_jobs(jobs, workers, run_chromosome, started, event, completed, stopped)
    # Reuse the unchanged handler to bind artifacts/manifests in original chromosome
    # order and to build integrated maps sequentially. Every unit is now a cache hit.
    handler(context, config)
