"""Bounded per-file S11 workers; parent alone owns ordering, UI and run state."""

from recombination.core.pipeline_runner import Context, Stage, StageError, digest, read_json
from recombination.core.d3u_execution import worker_plan
from recombination.core.worker_pool import run_jobs
from recombination.core import deliverable_validation as validation


def run_output_check(job, emit, cancelled):
    from recombination.analysis.d3u_workers import WorkerRunner
    from recombination.core.final_results import validate_entry
    runner = WorkerRunner(job, emit, cancelled)
    runner.state["stages"].update(job["parents"])
    context = Context(runner, Stage("S11", "Output validation worker"), job["signature"])
    with runner.progress_lifecycle.scope():
        if job["mode"] == "integrity":
            context.progress("Checking integrity: " + job["entry"]["name"], force=True)
            validation.integrity(context, job["entry"])
            return {"id": job["entry"]["id"]}
        result = validate_entry(context, job["config"], job["entry"])
    return {"id": result["id"], "empty": result["empty"], "artifacts": context.artifacts}


def check_outputs(context, config, entries, mode):
    from recombination.core.final_results import validate_entry, validation_recipe
    plan = worker_plan(context, config, len(entries))
    reporter = getattr(context.runner, "d3u_progress", None)
    if reporter is not None:
        reporter.prepare_workers(plan, len(entries), mode)
    context.runner.event("S11", "running", "WORKER_PLAN", "Output validation worker limits", **plan, mode=mode)
    label = "Verified final deliverable integrity" if mode == "integrity" else "Validated requested deliverables"
    context.progress(label, 0, len(entries), "files", True)
    if plan["active_workers"] <= 1:
        result = []
        for number, entry in enumerate(entries, 1):
            if mode == "integrity":
                validation.integrity(context, entry)
            else:
                result.append(validate_entry(context, config, entry))
            context.progress(label, number, len(entries), "files", True)
        return result
    # Only metadata crosses process boundaries, never CSV contents or rasters.
    jobs = [{"name": "validate-" + entry["id"], "entry": entry, "mode": mode,
             "config": config, "config_path": str(context.runner.config_path), "stage": "S11",
             "signature": context.signature, "verify_inputs": context.runner.verify_inputs, "shared_recipe": None,
             "parents": {"S09": context.runner.state["stages"]["S09"]}
                        if entry["producer_stage"] == "S09" and entry["family"] == "sites" else {}}
            for entry in entries]
    results, artifacts = {}, {}

    def started(slot, job, pid):
        if reporter:
            reporter.start_worker(slot, job, pid)

    def event(slot, job, message):
        extra = {k: v for k, v in message.items() if k not in {"action", "reason", "state"}}
        context.runner.event("S11", "running", message["action"], message["reason"],
                             worker_id=slot, filename=job["entry"]["name"], **extra)

    def completed(slot, job, result):
        entry = job["entry"]
        if result.get("id") != entry["id"] or entry["id"] in results:
            raise StageError("S11 worker returned an unexpected or duplicate file result.")
        if mode == "validation":
            recipe = validation_recipe(entry)
            signature = digest(recipe)
            receipt = context.runner.receipt(context.runner.path("pipeline/S11/%s/units/%s/complete.json" %
                                               (signature, job["name"])), signature)
            if receipt is None or receipt["artifacts"] != result.get("artifacts") or type(result.get("empty")) is not bool:
                raise StageError("S11 worker checkpoint is missing or disagrees with its result.")
            note = read_json(context.runner.resolve_artifact(receipt["artifacts"][0]))
            if note != {"recipe": recipe, "empty": result["empty"]}:
                raise StageError("S11 worker validation note disagrees with its expected identity.")
            artifacts[entry["id"]] = receipt["artifacts"]
        results[entry["id"]] = result
        if reporter:
            reporter.finish_worker(slot, job)
        context.progress(label, len(results), len(entries), "files", True)

    def stopped():
        if reporter:
            reporter.stop_workers()
    run_jobs(jobs, plan["active_workers"], run_output_check, started, event, completed, stopped)
    # Preserve producer order regardless of completion order. Individual receipts
    # remain durable even when interruption prevents this final binding step.
    if mode == "validation":
        for job in jobs:
            context.artifacts.extend(artifacts[job["entry"]["id"]])
            context.units.add(job["name"])
        return [{**entry, "empty": results[entry["id"]]["empty"]} for entry in entries]
    return []


def execute_results(context, config, handler):
    entries, notes = validation.select(context, config)
    context.validation_results = check_outputs(context, config, entries, "validation"), notes
    handler(context, config)


def verify_outputs(context, config, entries):
    from recombination.core.result_progress import report_results
    # Finalization also runs on whole-stage reuse. Retain the same integrity
    # guard there, with parallel workers and parent-only progress reporting.
    with report_results(context, config):
        check_outputs(context, config, entries, "integrity")
