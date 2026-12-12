"""Interactive selection and compact progress for portable run exports."""

import re
import shutil
import sys
import time

from recombination.cli import console_ui as ui
from recombination.cli.setup_form import choice, section
from recombination.core import run_export as exports
from recombination.core.pipeline_runner import run_lock, read_json
from recombination.core.path_utils import contained_path


def size(value):
    for unit in ("B", "KiB", "MiB", "GiB", "TiB"):
        if value < 1024 or unit == "TiB":
            return "%.1f %s" % (value, unit)
        value /= 1024


def parse_selection(raw, entries):
    """All-or-nothing selection by displayed indices/ranges or exact filename."""
    if not raw.strip():
        return set()
    selected = set()
    for token in raw.split(","):
        token = token.strip()
        if re.fullmatch(r"[0-9]+(?:-[0-9]+)?", token):
            values = [int(n) for n in token.split("-")]
            start, end = values[0], values[-1]
            if not 1 <= start <= end <= len(entries):
                raise ValueError("Choose indices or ranges from the displayed list.")
            selected.update(e["id"] for e in entries[start - 1:end])
        else:
            matches = [e for e in entries if e["name"] == token]
            if len(matches) != 1:
                raise ValueError("Filename is missing or ambiguous; use its displayed numeric index.")
            selected.add(matches[0]["id"])
    return selected


def file_label(entry):
    attributes = [str(entry[k]) for k in ("chromosome", "signal", "columns") if entry.get(k) is not None]
    return "%s | %s | %s%s" % (entry["name"], entry["format"].upper(), size(entry["size"]),
                                (" | " + ", ".join(attributes)) if attributes else "")


def choose_files(entries, selected, input_fn):
    for number, entry in enumerate(entries, 1):
        print("[%d] %s%s" % (number, file_label(entry), " [selected]" if entry["id"] in selected else ""))
    print("\nEnter indices, ranges (1,3-5), or exact unambiguous filenames, separated by commas.")
    print("Default: None — leave empty")
    while True:
        try:
            return parse_selection(ui.read_input("\nYour input: ", input_fn), entries)
        except ValueError as error:
            ui.error(str(error))


def subgroups(stage, entries):
    if stage == "S05":
        return [(label, [e for e in entries if e["family"] == family]) for family, label in
                (("occurrences", "D3U occurrences"), ("individual", "Individual motifs"),
                 ("paired", "Paired motifs"), ("integrated", "Integrated maps"))]
    if stage == "S08":
        return [("Individual figures", [e for e in entries if e["family"] == "individual"]),
                ("Combined panel", [e for e in entries if e["family"] == "panel"])]
    if stage == "S10":
        return [("Individual figures", [e for e in entries if e["family"] == "individual"])] + [
            ("%d-column panels" % n, [e for e in entries if e["family"] != "individual" and e.get("columns") == n])
            for n in (2, 3)]
    return []


def choose_group(title, stage, entries, selected, input_fn, nested=False):
    section(title)
    if not entries:
        print("No available result files in this group.")
        return selected
    ids = {e["id"] for e in entries}
    answer = choice("Files to include", "Available files: %d\nTotal size: %s\nCurrently selected: %d" %
                    (len(entries), size(sum(e["size"] for e in entries)), len(ids & selected)),
                    ["All files in this group", "None", "Choose within this group"], input_fn, default=2)
    if answer == 1:
        return selected | ids
    if answer == 2:
        return selected - ids
    children = [] if nested else subgroups(stage, entries)
    if not children:
        return (selected - ids) | choose_files(entries, selected, input_fn)
    for label, files in children:
        if files:
            selected = choose_group(label, stage, files, selected, input_fn, nested=True)
    return selected


def selection_dialog(catalog, input_fn=input):
    section("EXPORT SELECTION")
    config = catalog["provenance"]["configuration"]
    print("Run ID: %s\nTitle: %s\nSpecies: %s\nAssembly: %s" %
          (catalog["run_id"], config["run"].get("title") or "Not set", config["reference"]["species"], config["reference"]["assembly"]))
    print("Available result files: %d\nTotal size (uncompressed): %s\nArchive format: 7z" %
          (len(catalog["files"]), size(sum(e["size"] for e in catalog["files"]))))
    print("Press Enter to accept the displayed Default. Press Ctrl+C to cancel.")
    answer = choice("Selection mode", "", ["All available result files", "Choose by group", "Cancel"], input_fn, default=2)
    if answer == 3:
        return None
    selected = {e["id"] for e in catalog["files"]} if answer == 1 else set()
    if answer == 2:
        for number, (stage, label) in enumerate(exports.GROUPS, 1):
            selected = choose_group("[%d/5] %s" % (number, label.upper()), stage,
                                    [e for e in catalog["files"] if e["producer_stage"] == stage], selected, input_fn)
    while True:
        section("REVIEW EXPORT")
        entries = [e for e in catalog["files"] if e["id"] in selected]
        for entry in entries:
            print(file_label(entry))
        print("\nSelected result files: %d\nUncompressed result size: %s\nArchive format: 7z" %
              (len(entries), size(sum(e["size"] for e in entries))))
        print("Also included: export_manifest.json and README_Export.txt.\nCompressed size is known after packing.")
        answer = choice("Next action", "", ["Create archive", "Change selections", "Cancel"], input_fn, default=2)
        if answer == 3:
            return None
        if answer == 1:
            if entries:
                return [e["id"] for e in entries]
            ui.error("Select at least one result file before creating an archive.")
            continue
        # Direct group editing preserves every untouched group.
        stage_labels = [label for _, label in exports.GROUPS]
        group = choice("Edit a group", "Other selections are preserved.", stage_labels + ["Return to review"], input_fn, default=6)
        if group <= len(exports.GROUPS):
            stage, label = exports.GROUPS[group - 1]
            selected = choose_group(label.upper(), stage, [e for e in catalog["files"] if e["producer_stage"] == stage], selected, input_fn)


class ExportConsole:
    def __init__(self):
        self.rows, self.last, self.phase = 0, 0, None

    def show(self, **event):
        phase, done, total = event["phase"], event["done"], event["total"]
        terminal = event["status"] != "running"
        stamp = time.monotonic()
        if phase == self.phase and not terminal and stamp - self.last < .2:
            return
        phase_changed = phase != self.phase
        self.phase, self.last = phase, stamp
        suffix = " | " + event["status"].upper() if terminal else ""
        rows = ["EXPORT | %s %s %.1f%%%s" % (phase, ui.progress_bar(done, total), 100 * done / total if total else 100, suffix)]
        if "file_total" in event:
            rows[0] += " | %s / %s" % (size(done), size(total))
            rows.append("%s %s %s / %s" % (event["detail"], ui.progress_bar(event["file_done"], event["file_total"]),
                                                size(event["file_done"]), size(event["file_total"])))
        else:
            rows.append(event["detail"])
        if sys.stdout.isatty():
            width = max(20, shutil.get_terminal_size().columns - 1)
            if self.rows:
                print("\033[%dA" % self.rows, end="")
            for row in rows:
                print("\r\033[2K" + row[:width], flush=True)
            self.rows = 0 if terminal else len(rows)
        elif terminal or phase_changed or stamp - getattr(self, "logged", 0) >= 5:
            print("\n".join(rows), flush=True)
            self.logged = stamp


def export_run(config_path, workers=None, input_fn=input):
    console = ExportConsole()
    # Share the run's existing OS lock; export never races pipeline publication.
    with run_lock(contained_path(".pipeline.lock", config_path.parent)):
        context, catalog = exports.open_catalog(config_path)
        options = exports.compression_settings(context.runner.stored, workers)
        executable, version = exports.find_7zip()  # Before the selection dialogue or copying.
        tool = exports.SevenZip(executable, version)
        jobs = exports.ExportJob.pending(context, catalog)
        job = None
        if jobs:
            answer = choice("Unfinished exports", "Only exports matching the current results are listed.",
                            ["Resume " + j.folder.name for j in jobs] + ["Create a new export", "Cancel"], input_fn,
                            default=len(jobs) + 1)
            if answer == len(jobs) + 2:
                print("Export cancelled.")
                return 0
            if answer <= len(jobs):
                job = jobs[answer - 1]
                state = read_json(job.state_path)
                print("Resuming %s | %d selected result files" % (job.folder.name, len(state["selected"])))
        if job is None:
            selected = selection_dialog(catalog, input_fn)
            if selected is None:
                print("Export cancelled. No new export folder was created.")
                return 0
            job = exports.ExportJob.create(context, catalog, selected, options)
        try:
            result = job.execute(tool, console.show, options=options)
        except KeyboardInterrupt:
            ui.warning("Export interrupted. Valid copied files are retained; rerun export for the same run to resume.")
            return 130
        except (OSError, ValueError):
            ui.warning("Export failed. Temporary files are retained; rerun export for the same run to retry.")
            raise
        print(ui.styled("\nExport ready.", "success"))
        print("Paths below are relative to the selected run folder.")
        print("Archive: %s\nSize: %s\nSHA-256: %s\nChecksum file: %s.sha256" %
              (result["path"], size(result["size"]), result["sha256"], result["path"]))
        return 0
