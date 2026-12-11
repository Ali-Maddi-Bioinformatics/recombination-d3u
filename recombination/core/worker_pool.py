"""Bounded spawn workers: one task per slot, parent-only UI and run state."""

import multiprocessing
import queue
import time

from recombination.core.pipeline_runner import StageError


class WorkerCancelled(Exception):
    pass


def _worker_loop(slot, incoming, outgoing, cancelled, target):
    import os
    import signal
    from contextlib import redirect_stdout, redirect_stderr
    signal.signal(signal.SIGINT, signal.SIG_IGN)
    with open(os.devnull, "w") as silent, redirect_stdout(silent), redirect_stderr(silent):
        while not cancelled.is_set():
            job = incoming.get()
            if job is None:
                return
            def emit(event):
                message = {"type": "event", "slot": slot, "name": job["name"], "event": event}
                # Coalesce/drop only intermediate measurements under backpressure.
                if event["action"] == "PROGRESS" and event.get("progress_status", "running") == "running":
                    try:
                        outgoing.put_nowait(message)
                    except queue.Full:
                        pass
                else:
                    outgoing.put(message)
            try:
                value = target(job, emit, cancelled)
                outgoing.put({"type": "result", "slot": slot, "name": job["name"], "value": value})
            except WorkerCancelled:
                outgoing.put({"type": "cancelled", "slot": slot, "name": job["name"]})
                return
            except BaseException as error:
                import traceback
                from pathlib import Path
                site = traceback.extract_tb(error.__traceback__)[-1]
                reason = str(error) if isinstance(error, StageError) else "Worker failed (%s at %s:%d)." % (
                    type(error).__name__, Path(site.filename).name, site.lineno)
                cause = error.__context__
                if cause is not None and not isinstance(error, StageError):
                    reason += " Cause: %s, OS code %s." % (type(cause).__name__, getattr(cause, "winerror", getattr(cause, "errno", None)))
                frames = traceback.extract_tb(error.__traceback__)[-3:]
                reason += " Site: " + ", ".join("%s:%d" % (Path(frame.filename).name, frame.lineno) for frame in frames)
                outgoing.put({"type": "error", "slot": slot, "name": job["name"], "reason": reason})
                return


def run_jobs(jobs, workers, target, started, event, completed, stopped):
    """Keep at most `workers` tasks active; drain committed results on cancellation."""
    ctx = multiprocessing.get_context("spawn")
    outgoing, cancelled = ctx.Queue(maxsize=max(128, workers * 128)), ctx.Event()
    processes, inputs, active = {}, {}, {}
    remaining = iter(jobs)

    def dispatch(slot):
        job = next(remaining, None)
        if job is not None:
            active[slot] = job
            inputs[slot].put(job)
            started(slot, job, processes[slot].pid)

    def receive(message, draining=False):
        slot = message["slot"]
        job = active.get(slot)
        if job is None or message["name"] != job["name"]:
            raise StageError("Worker returned a result for an unexpected task.")
        kind = message["type"]
        if kind == "event":
            event(slot, job, message["event"])
        elif kind == "result":
            del active[slot]
            completed(slot, job, message["value"])
            if not draining:
                dispatch(slot)
        else:
            event(slot, job, {"action": "WORKER_INTERRUPTED" if kind == "cancelled" else "WORKER_FAILED",
                              "state": "running", "reason": message.get("reason", "Worker cancelled.")})
            del active[slot]
            if not draining:
                raise StageError(message.get("reason", "Worker stopped before completing its chromosome."))

    try:
        for slot in range(1, workers + 1):
            inputs[slot] = ctx.Queue(maxsize=1)
            process = ctx.Process(target=_worker_loop, args=(slot, inputs[slot], outgoing, cancelled, target))
            processes[slot] = process
            process.start()
            dispatch(slot)
        while active:
            try:
                receive(outgoing.get(timeout=.2))
            except queue.Empty:
                for slot in active:
                    if processes[slot].exitcode is not None:
                        raise StageError("A worker exited unexpectedly; published checkpoints are retained.")
    except BaseException:
        cancelled.set()
        stopped()
        deadline = time.monotonic() + 30
        while active and time.monotonic() < deadline:
            try:
                receive(outgoing.get(timeout=.2), draining=True)
            except queue.Empty:
                if all(processes[slot].exitcode is not None for slot in active):
                    break
            except Exception:
                # Preserve the original failure; child checkpoint receipts remain durable.
                break
        raise
    finally:
        cancelled.set()
        for incoming in inputs.values():
            try:
                incoming.put_nowait(None)
            except queue.Full:
                pass
        for process in processes.values():
            if process.pid is None:
                continue
            process.join(timeout=1)
            if process.is_alive():
                process.terminate()
                process.join(timeout=2)
            if process.is_alive():
                process.kill()
                process.join()
        for incoming in inputs.values():
            incoming.cancel_join_thread()
            incoming.close()
        outgoing.cancel_join_thread()
        outgoing.close()
