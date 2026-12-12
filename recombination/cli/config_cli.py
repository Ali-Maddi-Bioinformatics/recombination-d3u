"""Console adapter for run configuration. Scientific modules do not prompt."""

import argparse
import sys
from pathlib import Path

from recombination.config.run_config import (ConfigError, load_config, new_template, prerequisite_issues,
                        reserve_output, save_new_config, validate_config, RUN_ID_PATTERN, validation_notes,
                        execution_settings)
from recombination.cli.setup_form import choice, guided_config, section
from recombination.core.path_utils import require_relative, filesystem_error, contained_path
from recombination.cli import console_ui as ui
from recombination.reference.genome_inputs import materialize_reuse

from recombination.core.project_paths import PROJECT_ROOT


class ConsoleParser(argparse.ArgumentParser):
    def error(self, message):
        # argparse otherwise echoes arbitrary invalid path arguments verbatim.
        if "invalid choice:" in message or "unrecognized arguments:" in message:
            message = "invalid command or argument; use --help for available options"
        self.print_usage(sys.stderr)
        ui.error(message, retry=False, stream=sys.stderr)
        self.exit(2)


def report(path, prepare_output=False, show_notes=True):
    stored = load_config(path)
    config = validate_config(stored, path)
    if prepare_output:
        reserve_output(config, path)
    section("INPUT VALIDATION")
    print(ui.styled("Configuration valid. The saved settings passed validation.", "success"))
    print("Run ID:\n  %s\nInput file:\n  %s\nOutput folder:\n  %s" %
          (config["run"]["id"], "input.json", stored["paths"]["output_dir"]))
    if show_notes:
        for note in validation_notes(stored):
            ui.warning(note)
    issues = prerequisite_issues(config, path)
    for issue in issues:
        ui.warning("Reference preparation pending: " + issue)
    if not issues:
        print("Reference paths are available. Use run to check preparation state and file integrity.")
    print("Setup complete. Scientific analysis has not started yet.")
    return 3 if issues else 0


def setup(workspace, path=None, interactive=False, input_fn=input, execution_defaults=None):
    if path is not None:
        raise ConfigError("input: new runs choose their own input location; select a run ID to resume")
    config, destination = new_template(workspace, path)
    if execution_defaults:
        config["execution"] = execution_settings(config, execution_defaults)
    pending_imports = []
    if interactive:
        config = guided_config(config, destination, input_fn, pending_imports=pending_imports)
        if config is None:
            print("Setup cancelled. No input file was saved.")
            return 0
    save_new_config(config, destination)
    persisted = load_config(destination)
    reserve_output(persisted, destination)
    print(ui.styled("Settings saved successfully: input.json", "success"))
    print("Run ID: " + persisted["run"]["id"])
    try:
        for plan in pending_imports:
            materialize_reuse(plan, destination)
    except KeyboardInterrupt:
        ui.warning("Genome copy interrupted. input.json was saved; the original genome is unchanged. "
                   "Check this run's local genome input before continuing.")
        return 130
    if not interactive:
        print("Review the template defaults and source selections before use.")
        print('Validate with: python main.py validate %s' % persisted["run"]["id"])
        return 0
    return report(destination, prepare_output=True, show_notes=False)


def missing_input_menu(workspace, path=None, input_fn=input):
    section("SET UP A NEW RUN")
    selected = choice("How would you like to provide the inputs?", "", [
        "Create an input.json template to edit yourself",
        "Answer guided questions and save input.json"], input_fn)
    return setup(workspace, path, selected == 2, input_fn)


def main(argv=None):
    ui.configure("auto")
    def relative_argument(value):
        try:
            return Path(require_relative(value))
        except ValueError as error:
            raise argparse.ArgumentTypeError(str(error)) from None
    parser = ConsoleParser(description="Run setup and input validation.")
    parser.add_argument("--color", choices=("auto", "always", "never"), default="auto",
                        help="Console colors: auto-detect (default), always, or never.")
    parser.add_argument("--run", help="Select an existing run ID and reserve/verify its output folder.")
    parser.add_argument("--config", type=relative_argument, help="Existing input.json inside the configured workspace.")
    parser.add_argument("--workspace", type=relative_argument, default=Path("workspace"),
                        help="Workspace location inside the project; default: workspace.")
    commands = parser.add_subparsers(dest="command")
    init = commands.add_parser("init", help="Create a template, or ask guided questions.")
    init.add_argument("--workspace", type=relative_argument, default=None, dest="init_workspace",
                      help="Workspace location inside the project; default: workspace.")
    modes = init.add_mutually_exclusive_group()
    modes.add_argument("--interactive", action="store_true")
    modes.add_argument("--demo", action="store_true", help="Create a tiny synthetic local reference; no downloads.")
    init.add_argument("--workers", type=int, help="Save the initial global worker ceiling (default: available logical CPUs minus one, minimum 1).")
    init.add_argument("--s04-workers", type=int, help="Save an initial S04 worker limit.")
    init.add_argument("--s05-workers", type=int, help="Save an initial S05 worker limit.")
    init.add_argument("--s09-workers", type=int, help="Save an initial S09 worker limit.")
    init.add_argument("--s11-workers", type=int, help="Save an initial S11 validation worker limit.")
    init.add_argument("--color", choices=("auto", "always", "never"), default=None, dest="init_color",
                      help="Console colors: auto, always, or never.")
    validate = commands.add_parser("validate", help="Validate without prompting or writing files.")
    validate.add_argument("run_id", help="Existing run ID (or an input.json path inside the workspace).")
    run = commands.add_parser("run", help="Traverse the durable pipeline and resume valid checkpoints.")
    run.add_argument("run_id", help="Existing run ID inside the configured workspace.")
    run.add_argument("--verify-inputs", action="store_true",
                     help="Rehash local inputs and shared-cache objects instead of trusting unchanged metadata.")
    run.add_argument("--workers", type=int, help="Run-only ceiling for parallel stages; 1 selects sequential execution.")
    run.add_argument("--s04-workers", type=int, help="Run-only S04 worker limit (within --workers/config ceiling).")
    run.add_argument("--s05-workers", type=int, help="Run-only S05 worker limit (within --workers/config ceiling).")
    run.add_argument("--s09-workers", type=int, help="Run-only S09 worker limit (within --workers/config ceiling).")
    run.add_argument("--s11-workers", type=int, help="Run-only S11 validation limit (within --workers/config ceiling).")
    cache = commands.add_parser("cache", help="Inspect the workspace shared cache without modifying artifacts.")
    cache.add_argument("action", choices=("status",))
    export = commands.add_parser("export", help="Interactively package selected completed-run results in a portable 7z archive.")
    export.add_argument("run_id", help="Completed run ID inside the configured workspace.")
    export.add_argument("--workers", type=int, help="Export-only 7-Zip thread ceiling; input.json is unchanged.")
    args = parser.parse_args(argv)
    ui.configure(getattr(args, "init_color", None) or args.color)
    try:
        if sum((args.config is not None, args.run is not None, args.command is not None)) > 1:
            raise ConfigError("CLI: select one run or one command")
        workspace = contained_path(str(getattr(args, "init_workspace", None) or args.workspace), PROJECT_ROOT)
        if args.command == "cache":
            from recombination.core.shared_cache import SharedCache
            data = SharedCache(workspace).status()
            print("Shared cache: %d objects | %.2f MiB | %d artifact bundles" %
                  (data["objects"], data["object_bytes"] / 1048576, data["bundles"]))
            print("Automatic cache cleanup: disabled")
            return 0

        def locate(selector):
            value = require_relative(selector)
            if RUN_ID_PATTERN.fullmatch(value):
                lexical = workspace / value / "input.json"
            else:
                lexical = Path.cwd() / value
                if workspace not in lexical.parents:
                    lexical = workspace / value
            if (lexical.name != "input.json" or lexical.parent.parent != workspace
                    or not RUN_ID_PATTERN.fullmatch(lexical.parent.name)):
                raise ConfigError("input: select a run ID inside the configured workspace")
            path = contained_path(lexical.relative_to(workspace).as_posix(), workspace)
            if path != lexical:
                raise ConfigError("input: a run or configuration link cannot redirect to another location")
            return path
        if args.command == "export":
            from recombination.cli.export_cli import export_run
            from recombination.core.pipeline_runner import StageError
            try:
                return export_run(locate(args.run_id), workers=args.workers)
            except StageError as error:
                ui.error("Export failed: " + str(error), retry=False, stream=sys.stderr)
                return 1
            except OSError as error:
                ui.error("Export failed: " + filesystem_error(error), retry=False, stream=sys.stderr)
                return 1
            except KeyboardInterrupt:
                ui.warning("Export cancelled. Original results and pipeline checkpoints are unchanged.")
                return 130
        if args.command == "init":
            initial_workers = {"max_workers": args.workers, "S04": args.s04_workers, "S05": args.s05_workers,
                               "S09": args.s09_workers, "S11": args.s11_workers}
            if args.demo:
                from recombination.reference.reference_demo import create_demo
                config, path = create_demo(workspace, execution_defaults=initial_workers)
                print("Tiny synthetic M3 reference created. These are test sequences, not biological reference data.")
                print("Run ID: " + config["run"]["id"])
                command = "python main.py "
                if workspace != PROJECT_ROOT / "workspace":
                    command += "--workspace " + workspace.relative_to(PROJECT_ROOT).as_posix() + " "
                print("Run with: " + command + "run " + config["run"]["id"])
                return 0
            if args.interactive and not sys.stdin.isatty():
                raise ConfigError("setup: guided mode requires a terminal; use a template or input file")
            return setup(workspace, interactive=args.interactive, execution_defaults=initial_workers)
        if args.command == "validate":
            return report(locate(args.run_id))
        if args.command == "run":
            from recombination.core.pipeline_runner import Runner
            from recombination.core.pipeline_stages import reference_stages_for
            path = locate(args.run_id)
            stored = load_config(path)
            section("PIPELINE — CHECK AND RESUME")
            progress_width = [0]
            from recombination.cli.chromosome_progress import ChromosomeConsole
            from recombination.cli.d3u_progress import D3UConsole
            chromosome_console = ChromosomeConsole()
            d3u_console = D3UConsole()

            def show(event):
                if (event.get("chromosome_batch") or event.get("d3u_batch")) and progress_width[0]:
                    print()
                    progress_width[0] = 0
                if d3u_console.show(event):
                    return
                if chromosome_console.show(event):
                    return
                if event["action"] == "PROGRESS":
                    done, total = event["completed"], event["total"]
                    details = ""
                    if done is not None:
                        if event["unit"] == "bytes":
                            def byte_size(value):
                                if value < 1024:
                                    return "%d B" % value
                                return "%.1f KiB" % (value / 1024) if value < 1048576 else "%.1f MiB" % (value / 1048576)
                            details = " | " + ui.progress_bar(done, total) + " " + byte_size(done)
                            if total:
                                details += " / %s (%.1f%%)" % (byte_size(total), min(100, 100 * done / total))
                        else:
                            details = " | %s%s%s %s" % ((ui.progress_bar(done, total) + " ") if total else "",
                                format(done, ","), (" / " + format(total, ",")) if total else "", event["unit"])
                            if total:
                                details += " (%.1f%%)" % min(100, 100 * done / total)
                        if event["unit"] == "bytes" and event["rate_per_second"] > 0:
                            details += " | %.1f MiB/s" % (event["rate_per_second"] / 1048576)
                        if total is None and event["elapsed_seconds"] >= 2:
                            details += " | %.0fs elapsed" % event["elapsed_seconds"]
                        if event["remaining_seconds"] is not None and event["elapsed_seconds"] >= 2:
                            minutes, seconds = divmod(event["remaining_seconds"], 60)
                            details += " | ETA %dm %02ds" % (minutes, seconds)
                    label = "%s | %s%s" % (event["stage_id"], event["reason"], details)
                    terminal = event.get("progress_status", "running") != "running"
                    if terminal:
                        label += " | " + event["progress_status"].upper()
                    if sys.stdout.isatty():
                        print("\r" + label.ljust(progress_width[0]), end="", flush=True)
                        progress_width[0] = len(label)
                        if terminal:
                            print()
                            progress_width[0] = 0
                    else:
                        print(label, flush=True)
                    return
                if progress_width[0]:
                    print()
                    progress_width[0] = 0
                if event["action"] == "SUMMARY":
                    summary = event["counts"]
                    print("\nCompleted: {completed} | Reused: {reused} | Blocked: {blocked} | "
                          "Failed: {failed} | Disabled: {disabled} | Interrupted: {interrupted}".format(**summary))
                    print("State: %s/state.json\nEvents: %s/logs/events.jsonl" %
                          (stored["paths"]["output_dir"], stored["paths"]["output_dir"]))
                    return
                label = "%s%s — %s" % ((event["stage_id"] + " | ") if event["stage_id"] else "",
                                         event["action"], event["reason"])
                if event["action"].startswith("UNIT_") and event.get("unit"):
                    label += " [" + event["unit"] + "]"
                style = "error" if event["state"] == "failed" else "warning" if event["state"] in (
                    "blocked", "interrupted", "stale") else "success" if event["state"] == "completed" else "section"
                print(ui.styled("\n" + label, style), flush=True)

            try:
                return Runner(path, lambda c: reference_stages_for(c, path.parent), on_event=show,
                              verify_inputs=args.verify_inputs, execution_overrides={
                                  "max_workers": args.workers, "S04": args.s04_workers,
                                  "S05": args.s05_workers, "S09": args.s09_workers, "S11": args.s11_workers}).run()
            except KeyboardInterrupt:
                ui.warning("Pipeline interrupted. Saved settings and validated checkpoints are retained; rerun the same command.")
                return 130
        if args.run is not None:
            return report(locate(args.run), prepare_output=True)
        if args.config is not None:
            return report(locate(str(args.config)), prepare_output=True)
        if not sys.stdin.isatty():
            raise ConfigError("input: supply --run RUN_ID, validate RUN_ID, or init; interactive input is unavailable")
        return missing_input_menu(workspace)
    except (ConfigError, OSError, ValueError) as error:
        ui.error("Input error: %s" % (filesystem_error(error) if isinstance(error, OSError) else str(error)),
                 retry=False, stream=sys.stderr)
        return 2
    except RuntimeError:
        ui.error("Input error: filesystem link cannot be resolved inside the run.", retry=False, stream=sys.stderr)
        return 2
    except (EOFError, KeyboardInterrupt):
        print("\n\nSetup cancelled. No input file was saved.\n", file=sys.stderr)
        return 130
