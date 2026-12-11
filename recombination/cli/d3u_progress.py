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
        elif phase == "integrated":
            rows = [self.bar("Built integrated D3U maps", batch["done"], batch["total"], "tables", status),
                    "Current signal: " + (batch["current"] or "Preparing") + " | " + batch["detail"]]
        else:
            label = "Extracted D3U chromosomes" if stage == "S04" else "Built chromosome D3U maps"
            sub_label, unit = (("Completed D3U patterns", "patterns") if stage == "S04"
                               else ("Registered D3U maps", "maps"))
            rows = [self.bar(label, batch["done"], batch["total"], "chromosomes", status),
                    self.bar(sub_label + " — " + (batch["current"] or "Preparing"),
                             batch["sub_done"], batch["sub_total"], unit, status)]
            if batch["detail"] and not final:
                rows[1] += " | " + batch["detail"]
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
        hidden = {"PROGRESS", "CACHE_HIT", "CACHE_MISS", "CACHE_SAVE",
                  "UNIT_START", "UNIT_DONE", "UNIT_SKIP", "D3U_UPDATE"}
        if action not in hidden | {"D3U_START", "D3U_PHASE", "D3U_END"}:
            self.close()
            return False  # Never hide corruption, lock waits, warnings or errors.
        if action == "D3U_START":
            candidates = batch["shared_candidates"] + batch["private_candidates"]
            print("%s | Cache preflight: %d / %d chromosome candidates (%d shared, %d private); "
                  "%d missing. Validation precedes reuse." %
                  (stage, candidates, batch["chromosomes"], batch["shared_candidates"],
                   batch["private_candidates"], batch["chromosomes"] - candidates), flush=True)
        changed = self.previous is not None and self.previous["d3u_batch"]["phase"] != batch["phase"]
        if changed:
            self.render({**self.previous, "batch_status": "completed"}, final=True)
            self.close()
        stamp = time.monotonic()
        final = action == "D3U_END"
        if action == "D3U_START" or changed or final or stamp - self.last >= 2:
            self.render(event, final=final)
            self.last = stamp
        self.previous = event
        if final:
            print("%s | Checkpoint summary: %d shared reused; %d private reused; %d misses; %d saved. %s" %
                  (stage, batch["CACHE_HIT"], batch["UNIT_SKIP"], batch["CACHE_MISS"] + batch["UNIT_START"],
                   batch["CACHE_SAVE"] + batch["UNIT_DONE"], event["batch_status"].upper()), flush=True)
            self.previous = None
        return True
