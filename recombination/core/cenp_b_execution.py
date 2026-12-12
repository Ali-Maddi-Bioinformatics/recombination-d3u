"""S09 chromosome scheduling; children publish units, parent owns UI/state."""

from recombination.core.pipeline_runner import Context, Stage, StageError, digest
from recombination.core.worker_pool import run_jobs
from recombination.core.d3u_execution import worker_plan


def execute_candidates(context, config, handler):
    from recombination.analysis.cenp_b_pipeline import plan, recipe_for
    records = plan(context, config)
    prepare_chromosomes(context, config, records, [recipe_for(context, config, r) for r in records])
    handler(context, config)


def run_candidate(job, emit, cancelled):
    from recombination.analysis.d3u_workers import WorkerRunner
    from recombination.analysis.cenp_b_pipeline import chromosome_unit
    runner = WorkerRunner(job, emit, cancelled)
    context = Context(runner, Stage("S09", "CENP-B chromosome worker"), job["signature"])
    with runner.progress_lifecycle.scope():
        chromosome_unit(context, job["config"], job["record"], job["recipe"])
    return {"artifacts": context.artifacts}


def prepare_chromosomes(context, config, records, recipes):
    plan = worker_plan(context, config, len(records))
    workers = plan["active_workers"]
    context.runner.event("S09", "running", "WORKER_PLAN", "CENP-B chromosome worker limits",
                         **plan)
    if workers <= 1:
        return
    reporter = getattr(context.runner, "d3u_progress", None)
    jobs = [{"name": "scan-" + record["chromosome"], "record": record, "recipe": recipe,
             "config": config, "config_path": str(context.runner.config_path), "stage": "S09",
             "signature": context.signature, "shared_recipe": context.shared_recipe,
             "verify_inputs": context.runner.verify_inputs} for record, recipe in zip(records, recipes)]

    def started(slot, job, pid):
        if reporter:
            reporter.start_worker(slot, job, pid)

    def event(slot, job, message):
        values = {k: v for k, v in message.items() if k not in ("action", "reason", "state")}
        context.runner.event("S09", "running", message["action"], message["reason"],
                             worker_id=slot, chromosome=job["record"]["chromosome"], **values)

    def completed(slot, job, result):
        runner, signature = context.runner, digest(job["recipe"])
        if context.shared_recipe is not None:
            key = runner.cache.key(job["recipe"])
            bundle = runner.cache.lookup(key)
            if bundle is None:
                raise StageError("CENP-B worker shared checkpoint is missing or invalid.")
            artifacts = [{"storage": "cache", "artifact_id": key, "member": item["name"],
                          "size": item["size"], "sha256": item["sha256"]} for item in bundle["files"]]
        else:
            receipt = runner.receipt(runner.path("pipeline/S09/%s/units/%s/complete.json" %
                                                (signature, job["name"])), signature)
            if receipt is None:
                raise StageError("CENP-B worker private checkpoint is missing or invalid.")
            artifacts = receipt["artifacts"]
        if artifacts != result.get("artifacts"):
            raise StageError("CENP-B worker result disagrees with its checkpoint.")
        paths = [runner.resolve_artifact(item) for item in artifacts]
        runner.prepared_units[("S09", signature, job["name"])] = paths, artifacts
        if reporter:
            reporter.finish_worker(slot, job, artifacts)

    def stopped():
        if reporter:
            reporter.stop_workers()
    run_jobs(jobs, workers, run_candidate, started, event, completed, stopped)
