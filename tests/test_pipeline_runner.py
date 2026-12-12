"""Tiny synthetic DAGs exercise durability without executing genome analysis."""

import io
import json
import subprocess
import sys
import tempfile
import unittest
from contextlib import redirect_stdout
from pathlib import Path
from unittest.mock import patch

from recombination.cli import config_cli
from recombination.config import run_config as rc
from recombination.core.pipeline_runner import Runner, Stage, Context, ordered, run_lock, Blocked, atomic_json, read_json
from recombination.core.pipeline_stages import stages_for


class RunnerTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory(dir=Path(__file__).resolve().parent)
        self.addCleanup(temporary.cleanup)
        self.workspace = Path(temporary.name)
        self.config, self.path = rc.new_template(self.workspace)
        rc.save_new_config(self.config, self.path)
        self.output = self.path.parent / "output"
        self.calls = []
        self.events = []

    def handler(self, stage):
        def execute(context, config):
            def produce(folder):
                self.calls.append(stage)
                (folder / "table.txt").write_text("synthetic\n", encoding="utf-8")
                return ["table.txt"]
            context.unit("chromosome1", produce,
                         lambda paths: paths[0].read_text(encoding="utf-8") == "synthetic\n")
        return execute

    def graph(self):
        return [Stage("scan", "Scan", settings=lambda c: c["motifs"], handler=self.handler("scan")),
                Stage("bins", "Bins", ("scan",), settings=lambda c: c["analysis"]["bin_size_bp"],
                      handler=self.handler("bins")),
                Stage("plot", "Plot", ("bins",), settings=lambda c: c["outputs"]["dpi"],
                      handler=self.handler("plot")),
                Stage("cenp", "Independent CENP", handler=self.handler("cenp"))]

    def run_graph(self, stages=None, **options):
        runner = Runner(self.path, self.graph() if stages is None else stages,
                        on_event=self.events.append, **options)
        code = runner.run()
        return code, runner.state

    def change(self, edit):
        config = rc.load_config(self.path)
        edit(config)
        atomic_json(self.path, config)

    def test_completed_outputs_reused_without_calling_producers(self):
        self.assertEqual(self.run_graph()[0], 0)
        self.assertEqual(self.calls, ["scan", "bins", "plot", "cenp"])
        self.calls.clear()
        code, state = self.run_graph()
        self.assertEqual(code, 0)
        self.assertEqual(self.calls, [])
        self.assertEqual(state["summary"]["reused"], 4)

    def test_missing_dependency_names_module_without_exception_text_or_host_path(self):
        def missing(context, config):
            raise ModuleNotFoundError("Sensitive server location: /private/server/secret", name="pycirclize")
        code, state = self.run_graph([Stage("S08", "Circos", handler=missing)])
        self.assertEqual(code, 1)
        reason = state["stages"]["S08"]["reason"]
        self.assertIn("'pycirclize'", reason)
        self.assertIn("requirements-server.txt", reason)
        self.assertNotIn("/private", reason)
        self.assertNotIn("Sensitive", reason)

    def test_missing_project_module_requests_complete_deployment(self):
        def missing(context, config):
            raise ModuleNotFoundError("private path", name="recombination.analysis.circos_render")
        code, state = self.run_graph([Stage("S08", "Circos", handler=missing)])
        self.assertEqual(code, 1)
        self.assertIn("Deploy the complete", state["stages"]["S08"]["reason"])

    def test_missing_module_with_unsafe_name_is_redacted(self):
        def missing(context, config):
            raise ModuleNotFoundError("private text", name="../../private/server")
        code, state = self.run_graph([Stage("S08", "Circos", handler=missing)])
        self.assertEqual(code, 1)
        self.assertNotIn("private", state["stages"]["S08"]["reason"])

    def test_targeted_parameter_invalidation_preserves_independent_branch(self):
        self.run_graph()
        self.calls.clear()
        self.change(lambda c: c["analysis"].update(bin_size_bp=500000))
        self.run_graph()
        self.assertEqual(self.calls, ["bins", "plot"])
        self.calls.clear()
        self.change(lambda c: c["outputs"].update(dpi=300))
        self.run_graph()
        self.assertEqual(self.calls, ["plot"])
        self.calls.clear()
        self.change(lambda c: c.update(motifs=["(AT)3"]))
        self.run_graph()
        self.assertEqual(self.calls, ["scan", "bins", "plot"])

    def test_corrupt_same_size_output_invalidates_descendants(self):
        _, state = self.run_graph()
        artifact = self.path.parent / state["stages"]["scan"]["artifacts"][0]["path"]
        artifact.write_text("corrupted\n", encoding="utf-8")  # same size as synthetic
        self.calls.clear()
        self.run_graph()
        self.assertEqual(self.calls, ["scan", "bins", "plot"])
        self.assertTrue(any(e["action"] == "INVALIDATE" for e in self.events))

    def test_missing_output_repaired(self):
        _, state = self.run_graph()
        (self.path.parent / state["stages"]["plot"]["artifacts"][0]["path"]).unlink()
        self.calls.clear()
        self.run_graph()
        self.assertEqual(self.calls, ["plot"])

    def test_content_units_reuse_sibling_signature_but_reject_another_stage(self):
        def execute(context, config):
            self.calls.append("content")
            child = Context(context.runner, context.stage, "a" * 64)
            child.unit("chromosome", self.produce, lambda paths: True, shared=False)
            context.artifacts.extend(child.artifacts)
        stages = [Stage("content", "Content", handler=execute, content_units=True),
                  Stage("other", "Other", handler=self.handler("other"))]
        _, state = self.run_graph(stages)
        self.calls.clear()
        self.assertEqual(self.run_graph(stages)[1]["summary"]["reused"], 2)
        self.assertEqual(self.calls, [])
        record = state["stages"]["content"]
        receipt = self.path.parent / record["receipt"]
        forged = read_json(receipt)
        forged["artifacts"] = state["stages"]["other"]["artifacts"]
        atomic_json(receipt, forged)
        _, repaired = self.run_graph(stages)
        self.assertEqual(self.calls, ["content"])
        self.assertEqual(repaired["stages"]["content"]["state"], "completed")

    def test_interruption_resumes_completed_unit_and_keeps_unvisited_pending(self):
        interrupted = [True]

        def handler(context, config):
            self.handler("first")(context, config)
            if interrupted[0]:
                raise KeyboardInterrupt()
            context.unit("chromosome2", lambda folder: self.produce(folder), lambda paths: True)

        stages = [Stage("scan", "Scan", handler=handler),
                  Stage("later", "Later", ("scan",), handler=self.handler("later"))]
        code, state = self.run_graph(stages)
        self.assertEqual(code, 130)
        self.assertEqual(state["stages"]["scan"]["state"], "interrupted")
        self.assertEqual(state["stages"]["later"]["state"], "pending")
        interrupted[0] = False
        self.calls.clear()
        self.assertEqual(self.run_graph(stages)[0], 0)
        self.assertEqual(self.calls, ["later"])
        self.assertTrue(any(e["action"] == "UNIT_SKIP" for e in self.events))

    def produce(self, folder):
        (folder / "result.txt").write_text("tiny", encoding="utf-8")
        return ["result.txt"]

    def test_running_state_after_process_exit_is_recovered(self):
        _, state = self.run_graph()
        state["stages"]["scan"]["state"] = "running"
        atomic_json(self.output / "state.json", state)
        self.calls.clear()
        self.run_graph()
        self.assertEqual(self.calls, [])
        self.assertTrue(any(e["action"] == "RECOVER" and e["stage_id"] == "scan" for e in self.events))

    def test_corrupt_state_rebuilt_from_verified_receipts(self):
        self.run_graph()
        (self.output / "state.json").write_text("{broken", encoding="utf-8")
        self.calls.clear()
        code, state = self.run_graph()
        self.assertEqual(code, 0)
        self.assertEqual(self.calls, [])
        self.assertEqual(state["summary"]["reused"], 4)
        self.assertEqual(len(list(self.output.glob("state.corrupt-*.json"))), 1)

    def test_incompatible_state_is_not_silently_discarded(self):
        self.run_graph()
        state = json.loads((self.output / "state.json").read_text())
        state["version"] = 999
        atomic_json(self.output / "state.json", state)
        with self.assertRaises(rc.ConfigError):
            self.run_graph()

    def test_failed_validation_does_not_publish_checkpoint(self):
        def bad(context, config):
            context.unit("bad", self.produce, lambda paths: False)
        code, state = self.run_graph([Stage("bad", "Bad", handler=bad),
                                     Stage("child", "Child", ("bad",), handler=self.handler("child")),
                                     Stage("other", "Other", handler=self.handler("other"))])
        self.assertEqual(code, 1)
        self.assertEqual(state["stages"]["child"]["state"], "blocked")
        self.assertEqual(state["stages"]["other"]["state"], "completed")
        self.assertEqual(list((self.output / "pipeline" / "bad").rglob("complete.json")), [])

    def test_receipt_path_traversal_is_not_trusted(self):
        _, state = self.run_graph()
        signature = state["stages"]["scan"]["signature"]
        receipts = list((self.output / "pipeline" / "scan" / signature).rglob("complete.json"))
        for path in receipts:
            value = json.loads(path.read_text())
            value["artifacts"][0]["path"] = "../outside.txt"
            atomic_json(path, value)
        self.calls.clear()
        self.run_graph()
        self.assertIn("scan", self.calls)

    def test_input_hash_change_and_forced_verification(self):
        source = self.path.parent / "input" / "test.fa"
        source.write_text(">a\nACGT\n", encoding="utf-8")
        stages = [Stage("scan", "Scan", inputs=lambda c: ["input/test.fa"], handler=self.handler("scan"))]
        self.run_graph(stages)
        self.calls.clear()
        self.run_graph(stages)
        self.assertEqual(self.calls, [])
        source.write_text(">a\nAAAA\n", encoding="utf-8")
        self.run_graph(stages, verify_inputs=True)
        self.assertEqual(self.calls, ["scan"])

    def test_missing_input_blocks_consumers_but_not_independent_work(self):
        stages = [Stage("scan", "Scan", inputs=lambda c: ["input/missing.fa"], handler=self.handler("scan")),
                  Stage("later", "Later", ("scan",), handler=self.handler("later")),
                  Stage("other", "Other", handler=self.handler("other"))]
        code, state = self.run_graph(stages)
        self.assertEqual(code, 3)
        self.assertEqual(self.calls, ["other"])
        self.assertEqual(state["stages"]["scan"]["state"], "blocked")

    def test_method_version_change_invalidates_stage_and_consumers(self):
        from dataclasses import replace
        self.run_graph()
        stages = self.graph()
        stages[0] = replace(stages[0], version="2")
        self.calls.clear()
        self.run_graph(stages)
        self.assertEqual(self.calls, ["scan", "bins", "plot"])

    def test_partial_event_append_repaired_without_losing_complete_lines(self):
        self.run_graph()
        log = self.output / "logs" / "events.jsonl"
        before = log.read_bytes()
        with log.open("ab") as target:
            target.write(b'{"partial":')
        self.run_graph()
        self.assertTrue(log.read_bytes().startswith(before))
        for line in log.read_text(encoding="utf-8").splitlines():
            json.loads(line)
        backups = list(log.parent.glob("events.partial-*.bin"))
        self.assertEqual(len(backups), 1)
        self.assertEqual(backups[0].read_bytes(), b'{"partial":')

    def test_publication_failure_never_marks_stage_complete(self):
        from recombination.core.pipeline_runner import atomic_json as publish

        def fail_receipt(path, value):
            if path.name == "complete.json":
                raise OSError("synthetic publication failure")
            publish(path, value)

        with patch("recombination.core.pipeline_runner.atomic_json", side_effect=fail_receipt):
            code, state = self.run_graph([Stage("scan", "Scan", handler=self.handler("scan"))])
        self.assertEqual(code, 1)
        self.assertEqual(state["stages"]["scan"]["state"], "failed")
        self.assertEqual(self.run_graph([Stage("scan", "Scan", handler=self.handler("scan"))])[0], 0)

    def test_lock_excludes_other_process_and_releases_after_exit(self):
        code = ("import sys; from pathlib import Path; from recombination.core.pipeline_runner import run_lock; "
                "from recombination.config.run_config import ConfigError\n"
                "try:\n with run_lock(Path(sys.argv[1])): pass\n"
                "except ConfigError: sys.exit(7)\n")
        lock = self.path.parent / ".pipeline.lock"
        with run_lock(lock):
            result = subprocess.run([sys.executable, "-c", code, str(lock)], capture_output=True)
            self.assertEqual(result.returncode, 7, result.stderr.decode())
        result = subprocess.run([sys.executable, "-c", code, str(lock)], capture_output=True)
        self.assertEqual(result.returncode, 0, result.stderr.decode())

    def test_graph_cycle_and_unknown_dependency_rejected(self):
        for stages in ([Stage("a", "A", ("b",)), Stage("b", "B", ("a",))],
                       [Stage("a", "A", ("missing",))], [Stage("../a", "A")]):
            with self.assertRaises(ValueError):
                ordered(stages)

    @patch("recombination.reference.reference_preparation.download", side_effect=Blocked("Synthetic test: network disabled."))
    def test_default_graph_reports_honest_boundary_and_relative_events(self, download):
        code, state = self.run_graph(stages_for)
        self.assertEqual(code, 3)
        self.assertEqual(state["stages"]["S00"]["state"], "completed")
        self.assertEqual(state["stages"]["S01"]["state"], "blocked")
        self.assertIn("network disabled", state["stages"]["S01"]["reason"])
        self.assertEqual(state["summary"]["completed"], 1)
        logs = (self.output / "logs" / "events.jsonl").read_text(encoding="utf-8")
        self.assertNotIn(str(self.workspace), logs)
        self.assertEqual(self.path.read_text(), json.dumps(self.config, indent=2, ensure_ascii=False) + "\n")

    @patch("recombination.reference.reference_preparation.download", side_effect=Blocked("Synthetic test: network disabled."))
    def test_cli_run_and_disabled_optional_branch(self, download):
        self.change(lambda c: c["optional_analyses"].update(cenp_b=False))
        with patch.object(config_cli, "PROJECT_ROOT", self.workspace), redirect_stdout(io.StringIO()) as console:
            code = config_cli.main(["--workspace", ".", "run", self.config["run"]["id"]])
        self.assertEqual(code, 3)
        self.assertIn("S01 | BLOCKED", console.getvalue())
        self.assertIn("State: output/state.json", console.getvalue())
        state = json.loads((self.output / "state.json").read_text())
        self.assertEqual(state["stages"]["S09"]["state"], "disabled")
        self.assertEqual(state["stages"]["S10"]["state"], "disabled")
        with patch.object(config_cli, "PROJECT_ROOT", self.workspace), redirect_stdout(io.StringIO()) as resumed:
            self.assertEqual(config_cli.main(["--workspace", ".", "run", self.config["run"]["id"]]), 3)
        self.assertIn("S00 | SKIP", resumed.getvalue())
        for path in self.output.rglob("*.json"):
            self.assertNotIn(str(self.workspace), path.read_text(encoding="utf-8"))


if __name__ == "__main__":
    unittest.main()
