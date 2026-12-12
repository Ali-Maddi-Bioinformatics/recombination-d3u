"""Fixed-row M4 display; detailed scientific events stay in events.jsonl."""

import shutil
import sys
import time

from recombination.cli import console_ui as ui


class D3UConsole:
    def __init__(self):
        self.active_rows, self.last = 0, 0
        self.previous = None

    def close(self):
        self.active_rows = 0

    @staticmethod
    def bar(label, done, total, unit, status=""):
        return "%s %s %d / %d %s (%.1f%%)%s" % (
            label, ui.progress_bar(done, total), done, total, unit,
            100 * done / total if total else 0, (" | " + status) if status else "")

    def render(self, event, final=False):
        batch, stage = event["d3u_batch"], event["stage_id"]
        phase = batch["phase"]
        status = event.get("batch_status", "running").upper() if final else ""
        if phase == "integrity":
            rows = [self.bar("Checking file integrity", batch["done"], batch["total"], "checkpoints", status)]
            if not final and batch["current"]:
                rows[0] += " | %s: %d / %d files" % (batch["current"], batch["file_done"], batch["file_total"])
            elif final and status != "COMPLETED" and batch["current"]:
                rows.append("Stopped at %s: %d / %d files verified" %
                            (batch["current"], batch["file_done"], batch["file_total"]))
        elif phase == "final_results":
            label = "Verified final deliverable integrity" if batch["current"] == "Final integrity verification" else "Validated requested deliverables"
            rows = [self.bar(label, batch["done"], batch["total"], "files", status)
                    if batch["total"] else "Preparing final deliverable selection"]
            rows.append(batch["current"] + " — " + batch["detail"] + ((" | " + status) if final else ""))
            if batch.get("workers"):
                rows = rows[:1]
                limit = max(1, (shutil.get_terminal_size().lines - 7) // 2) if sys.stdout.isatty() else len(batch["workers"])
                for worker in batch["workers"][:limit]:
                    rows.append("Worker %d — %s | %s" % (worker["slot"], worker["file"], worker["status"].upper()))
                    detail = worker["detail"]
                    if worker.get("unit") == "bytes" and worker.get("total"):
                        detail += " | %s %.1f / %.1f MiB (%.1f%%)" % (ui.progress_bar(worker["done"], worker["total"]),
                            worker["done"] / 1048576, worker["total"] / 1048576, 100 * worker["done"] / worker["total"])
                    rows.append("  " + detail)
                if limit < len(batch["workers"]):
                    rows.append("%d additional workers; details in events.jsonl" % (len(batch["workers"]) - limit))
        elif phase in {"cenp_histograms", "cenp_images"}:
            if phase == "cenp_histograms":
                rows = [self.bar("Counted CENP-B sites", batch["done"], batch["total"], "sites", status)
                        if batch["total"] else "CENP-B histograms | No sites; preserving zero bins"]
            else:
                rows = [self.bar("Completed CENP-B image tasks", batch["done"], batch["total"], "tasks", status)]
            rows.append(batch["current"] + " — " + batch["detail"] + ((" | " + status) if final else ""))
        elif phase == "figures":
            sectors = batch.get("activity", "sectors") == "sectors" and batch["sub_done"] < batch["sub_total"]
            rows = [self.bar("Completed Circos figures", batch["done"], batch["total"], "figures", status),
                    self.bar("Prepared sectors — " + (batch["current"] or "Preparing"),
                             batch["sub_done"], batch["sub_total"], "chromosomes", status) if sectors else
                    (batch["current"] or "Preparing") + " — " + (batch["detail"] or "Checking image checkpoint") +
                    ((" | " + status) if final else "")]
            if not batch["total"]:
                rows = ["No nuclear chromosomes; no Circos figures", "No rendering requested"]
            elif sectors and batch["detail"] and not final:
                rows[1] += " | " + batch["detail"]
        elif phase == "figure_panel":
            rows = ["Circos panel — " + batch["current"] + " | " +
                    (status if final else batch.get("task_status", "running").upper()), batch["detail"]]
        elif phase in {"statistics_final", "cenp_final"}:
            rows = [("CENP-B finalization — " if phase == "cenp_final" else "Statistics finalization — ") + batch["current"] + " | " +
                    (status if final else batch.get("task_status", "running").upper())]
            if phase == "cenp_final":
                rows.append(batch["detail"])
        elif phase == "integrated":
            rows = [self.bar("Built integrated D3U bins" if stage == "S06" else "Built integrated D3U maps", batch["done"], batch["total"], "tables", status),
                    "Current signal: " + (batch["current"] or "Preparing") + " | " + batch["detail"]]
        else:
            label = "Extracted D3U chromosomes" if stage == "S04" else "Built chromosome D3U maps"
            sub_label, unit = (("Completed D3U patterns", "patterns") if stage == "S04"
                               else ("Registered D3U maps", "maps"))
            if stage == "S06":
                label, sub_label, unit = "Binned D3U chromosomes", "Counted D3U pairs", "pairs"
            if stage == "S07":
                label, sub_label, unit = "Analyzed D3U chromosomes", "Completed Poisson pairs", "pairs"
            if stage == "S09":
                label, sub_label, unit = "Scanned CENP-B chromosomes", "Scanned sequence", "bases"
            rows = [self.bar(label, batch["done"], batch["total"], "chromosomes", status),
                    self.bar(sub_label + " — " + (batch["current"] or "Preparing"),
                             batch["sub_done"], batch["sub_total"], unit, status)]
            if stage == "S07" and batch["total"] == 0:
                rows = ["Analyzed D3U chromosomes | No analyzable chromosomes" + (" | " + status if status else ""),
                        "Poisson pairs | No tests performed"]
            if batch["detail"] and not final:
                rows[1] += " | " + batch["detail"]
            if batch.get("workers"):
                rows = rows[:1]
                cursor_space = max(1, (shutil.get_terminal_size().lines - 7) // 2)
                visible = batch["workers"][:cursor_space] if sys.stdout.isatty() else batch["workers"]
                for worker in visible:
                    state = worker["status"].upper()
                    rows.append("Worker %d — %s | %s%s" % (worker["slot"], worker["chromosome"], state,
                                (" | PID %d" % worker["pid"]) if worker.get("pid") else ""))
                    rows.append(self.bar("  " + sub_label, worker["sub_done"], worker.get("sub_total", batch["sub_total"]), unit,
                                         state if state in ("COMPLETED", "FAILED", "INTERRUPTED") else "")
                                + (" | " + worker["detail"] if worker["detail"] else ""))
                if len(visible) < len(batch["workers"]):
                    rows.append("%d additional workers active; details in events.jsonl" % (len(batch["workers"]) - len(visible)))
        cursor = sys.stdout.isatty() and ui.color_enabled(sys.stdout)
        if cursor:
            width = max(1, shutil.get_terminal_size().columns - 1)
            if self.active_rows:
                print("\033[%dA" % self.active_rows, end="")
            for row in rows:
                # Short labels preserve counts/percentages on ordinary 80-col terminals.
                if width < 105:
                    row = row.replace("Extracted D3U chromosomes", "Extracted chr").replace(
                        "Built chromosome D3U maps", "Built chr maps").replace(
                        "Completed D3U patterns", "Patterns").replace(
                        "Registered D3U maps", "Saved maps").replace("Checking file integrity", "Integrity")
                    row = row.replace(" chromosomes ", " chr ").replace(" patterns ", " D3Us ")
                print("\r\033[2K" + (stage + " | " + row)[:width])
            self.active_rows = 0 if final else len(rows)
        else:
            print("\n".join(stage + " | " + row for row in rows), flush=True)

    def show(self, event):
        batch = event.get("d3u_batch")
        if batch is None:
            self.close()
            return False
        action, stage = event["action"], event["stage_id"]
        if stage == "S11" and action == "WORKER_PLAN":
            self.close()
            print("S11 | CPU logical: %d; configured limit: %d; active workers: %d" %
                  (event["cpu_count"], event["configured_workers"], event["active_workers"]), flush=True)
        hidden = {"PROGRESS", "CACHE_HIT", "CACHE_MISS", "CACHE_SAVE",
                  "UNIT_START", "UNIT_DONE", "UNIT_SKIP", "D3U_UPDATE", "WORKER_MAP_REGISTERED",
                  "WORKER_FAILED", "WORKER_INTERRUPTED", "WORKER_PLAN"}
        if action not in hidden | {"D3U_START", "D3U_PHASE", "D3U_TASK", "D3U_END"}:
            self.close()
            return False  # Never hide corruption, lock waits, warnings or errors.
        if action == "D3U_START":
            candidates = batch["shared_candidates"] + batch["private_candidates"]
            label = batch.get("preflight_label", "figure" if stage == "S08" else "chromosome")
            if stage == "S11":
                print("S11 | Checking requested registered outputs; reusing valid checks under the existing integrity policy.", flush=True)
            else:
                print("%s | Cache preflight: %d / %d %s candidates (%d shared, %d private); "
                  "%d missing. Validation precedes reuse." %
                  (stage, candidates, batch["chromosomes"], label, batch["shared_candidates"],
                       batch["private_candidates"], batch["chromosomes"] - candidates), flush=True)
            if batch.get("worker_plan"):
                plan = batch["worker_plan"]
                print("%s | CPU logical: %d; configured limit: %d; active workers: %d" %
                      (stage, plan["cpu_count"], plan["configured_workers"], plan["active_workers"]), flush=True)
        changed = self.previous is not None and self.previous["d3u_batch"]["phase"] != batch["phase"]
        if changed:
            self.render({**self.previous, "batch_status": "completed"}, final=True)
            self.close()
        stamp = time.monotonic()
        final = action == "D3U_END"
        rendering_started = (stage == "S08" and batch["phase"] == "figures"
                             and batch.get("activity") == "rendering" and self.previous is not None
                             and self.previous["d3u_batch"].get("activity") != "rendering")
        rendering_started = rendering_started or (stage == "S10" and action == "PROGRESS"
                                                   and event.get("reason") == "Rendering and saving CENP-B image")
        if action in ("D3U_START", "D3U_TASK") or changed or final or rendering_started or stamp - self.last >= 2:
            self.render(event, final=final)
            self.last = stamp
        self.previous = event
        if final:
            print("%s | Checkpoint summary: %d shared reused; %d private reused; %d misses; %d saved. %s" %
                  (stage, batch["CACHE_HIT"], batch["UNIT_SKIP"], batch["CACHE_MISS"] + batch["UNIT_START"],
                   batch["CACHE_SAVE"] + batch["UNIT_DONE"], event["batch_status"].upper()), flush=True)
            self.previous = None
        return True
