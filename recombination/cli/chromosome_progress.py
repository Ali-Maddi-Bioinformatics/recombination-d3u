"""Compact console view; detailed chromosome events remain in events.jsonl."""

import shutil
import sys
import time

from recombination.cli import console_ui as ui


class ChromosomeConsole:
    def __init__(self):
        self.active = False
        self.last = 0

    def close(self):
        # Both rows already end in a newline. Stop replacing them after warnings.
        self.active = False

    def show(self, event):
        batch = event.get("chromosome_batch")
        if batch is None:
            self.close()
            return False
        action = event["action"]
        ordinary = {"PROGRESS", "CACHE_HIT", "CACHE_MISS", "CACHE_SAVE",
                    "UNIT_START", "UNIT_DONE", "UNIT_SKIP", "BATCH_UPDATE"}
        if action not in ordinary | {"BATCH_START", "BATCH_END"}:
            self.close()
            return False  # Warnings, invalid cache and lock waits stay visible.
        final = action == "BATCH_END"
        if action == "BATCH_START":
            print("S02 | Cache preflight: %d / %d chromosome candidates; %d without a shared candidate."
                  " Candidates will be validated before reuse." %
                  (batch["candidates"], batch["total"], batch["total"] - batch["candidates"]), flush=True)
        stamp = time.monotonic()
        if action != "BATCH_START" and not final and stamp - self.last < 2:
            return True
        self.last = stamp
        status = event.get("batch_status", "running").upper()
        total, done, checked = batch["total"], batch["done"], batch["checked"]
        suffix = " | " + status if final else ""
        rows = ["S02 | Prepared selected chromosomes %s %d / %d chromosomes (%.1f%%)%s" %
                (ui.progress_bar(done, total), done, total, 100 * done / total if total else 0, suffix),
                "S02 | Checking file integrity %s %d / %d chromosomes (%.1f%%)%s" %
                (ui.progress_bar(checked, total), done, total, 100 * checked / total if total else 0, suffix)]
        if batch["current"] and not final:
            rows[1] += " | %s: %s bases read" % (batch["current"], format(batch["bases"], ","))
        cursor = sys.stdout.isatty() and ui.color_enabled(sys.stdout)
        if cursor:
            width = max(1, shutil.get_terminal_size().columns - 1)
            if width < 110:
                rows[0] = rows[0].replace("Prepared selected chromosomes", "Prepared")
                rows[1] = rows[1].replace("Checking file integrity", "Integrity")
            if self.active:
                print("\033[2A", end="")
            for row in rows:
                print("\r\033[2K" + row[:width])
            self.active = not final
        else:
            print("\n".join(rows), flush=True)
        if final:
            print("S02 | Chromosome cache summary: %d reused; %d misses; %d saved. %s" %
                  (batch["CACHE_HIT"], batch["CACHE_MISS"], batch["CACHE_SAVE"], status), flush=True)
        return True
