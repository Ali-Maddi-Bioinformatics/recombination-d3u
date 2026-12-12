"""S09 integration acceptance on tiny local fixtures only; no network/genome scan."""

import csv
import io
import json
import tempfile
import unittest
from contextlib import redirect_stdout
from pathlib import Path
from unittest.mock import patch

from recombination.analysis import cenp_b_analysis as scan, cenp_b_pipeline as cenp
from recombination.config import run_config as rc
from recombination.core.pipeline_runner import Runner, Context, atomic_json
from tests.pipeline_scope import stages_through_s09 as reference_stages_for
from recombination.core.artifact_refs import resolve_location
from recombination.reference.reference_demo import create_demo
from tests.test_cenp_b_analysis import HIT, REVERSE_HIT, brute_force
from tests import test_d3u_pipeline as fixtures


class CENPBPipelineTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory(dir=Path(__file__).parent)
        self.addCleanup(temporary.cleanup)
        self.workspace = Path(temporary.name).resolve()

    def small(self, sequences=None, assembly="hs1"):
        helper = fixtures.D3UTests()
        helper.workspace = self.workspace
        path = helper.small_run(sequences or {"chr2": REVERSE_HIT + "NN" + HIT.lower(),
            "chr1": "N" + HIT[:-2] + "GTTCGTTGGAACCGGGA" + "NNN", "chrM": HIT})
        config = rc.load_config(path)
        config["reference"]["assembly"] = assembly
        config["execution"] = {"max_workers": 1, "stage_workers": {}}
        config["outputs"].update(d3u_tables=False, statistics=False, circos=False)
        config["optional_analyses"]["cenp_b"] = True
        atomic_json(path, config)
        return path

    def run_pipeline(self, path, workers=1, on_event=None, code=3):
        events = []
        def capture(event):
            events.append(event)
            if on_event:
                on_event(event)
        runner = Runner(path, lambda c: reference_stages_for(c, path.parent), on_event=capture,
                        execution_overrides={"max_workers": workers, "S09": workers})
        self.assertEqual(runner.run(), code, runner.state)
        return runner, events

    def output(self, path):
        return read_index(path)

    def tables(self, path):
        return {item["family"]: resolve_location(item["location"], path.parent).read_bytes()
                for item in self.output(path)["tables"]}

    def rows(self, path, family):
        return list(csv.DictReader(io.StringIO(self.tables(path)[family].decode())))

    def test_exact_old_scanner_and_independent_oracle_chrM_order_and_no_plot(self):
        path = self.small()
        with patch.object(scan, "plot_chromosome_histograms", side_effect=AssertionError("S10 only")), \
             patch.object(scan, "RUN_SITE_ANALYSIS", False):
            runner, events = self.run_pipeline(path)
        self.assertEqual(runner.state["stages"]["S09"]["state"], "completed")
        self.assertEqual(runner.state["stages"]["S10"]["state"], "disabled")
        self.assertEqual(self.output(path)["chromosomes"], ["chr01", "chr02", "chrM"])
        context = Context(runner, next(s for s in reference_stages_for(rc.load_config(path), path.parent) if s.id == "S09"), "oracle")
        records = cenp.plan(context, rc.load_config(path))
        expected_sites, expected_summary = [], []
        for record in records:
            source = resolve_location(record["path"], path.parent)
            output = self.workspace / "old-sites.csv"
            summary = scan.scan_chromosome(record["scan_name"], source, record["length"],
                record["centromere"], 7, "both", output)
            expected_summary.append({k: str(v) for k, v in summary.items()})
            with output.open(newline="") as handle:
                rows = list(csv.DictReader(handle, fieldnames=scan.SITE_FIELDS))
            expected_sites.extend(rows)
            sequence = "".join(source.read_text().splitlines()[1:])
            self.assertEqual([(int(r["Start_Locus"]), r["Strand"], r["Sequence"]) for r in rows], brute_force(sequence))
        self.assertEqual(self.rows(path, "sites"), expected_sites)
        self.assertEqual(self.rows(path, "summary"), expected_summary)
        mito = self.rows(path, "summary")[-1]
        self.assertEqual(mito["All_Sites_Within_Centromere"], "not_annotated")
        self.assertEqual(mito["Sites_Outside_Centromere"], "")
        self.assertTrue(any(int(r["Distance_from_previous"]) < 0 for r in expected_sites if r["Distance_from_previous"]))
        self.assertEqual([s for s in runner.state["stages"] if s in ("S04", "S05", "S06", "S07", "S08")
                          and runner.state["stages"][s]["state"] != "disabled"], [])
        self.assertNotIn(str(path.parent), json.dumps(self.output(path)))
        start = next(e for e in events if e["stage_id"] == "S09" and e["action"] == "D3U_START")
        self.assertEqual(start["d3u_batch"]["chromosomes"], 3)
        end = next(e for e in events if e["stage_id"] == "S09" and e["action"] == "D3U_END")
        self.assertEqual(end["d3u_batch"]["done"], end["d3u_batch"]["total"])

    def test_parallel_serial_exact_and_worker_overrides_do_not_change_settings(self):
        first, second = self.small(), self.small()
        self.run_pipeline(first)
        runner, events = self.run_pipeline(second, workers=2)
        self.assertEqual(self.tables(first), self.tables(second))
        plan = next(e for e in events if e["stage_id"] == "S09" and e["action"] == "WORKER_PLAN")
        self.assertEqual(plan["active_workers"], 2)
        self.assertEqual(rc.load_config(second)["execution"]["max_workers"], 1)
        self.assertTrue(any(e.get("worker_id") for e in events))
        with patch.object(scan, "scan_chromosome", side_effect=AssertionError("reuse")):
            _, again = self.run_pipeline(second, workers=1)
        self.assertTrue(any(e["stage_id"] == "S09" and e["action"] == "SKIP" for e in again))

    def test_assembly_links_aliases_unknown_and_empty_results(self):
        for assembly, label, db in (("GRCh38", "hg38", "db=hg38"), ("synthetic-private", "synthetic-private", None)):
            with self.subTest(assembly=assembly):
                path = self.small(assembly=assembly)
                self.run_pipeline(path)
                for family in ("sites", "summary"):
                    for row in self.rows(path, family):
                        self.assertEqual(row["Assembly"], label)
                        key = "Link_to_Location" if family == "sites" else "First_Site_Link"
                        self.assertIn(db, row[key]) if db else self.assertEqual(row[key], "")
        path = self.small({"chr1": "N" * 20, "chrM": "N" * 20})
        self.run_pipeline(path)
        self.assertEqual(self.rows(path, "sites"), [])
        self.assertEqual(len(self.rows(path, "summary")), 2)
        self.assertEqual(self.rows(path, "summary")[0]["All_Sites_Within_Centromere"], "no_sites")
        self.assertEqual(self.output(path)["total_sites"], 0)

    def test_interrupt_retains_completed_chromosome_then_atomic_table_recovery(self):
        path = self.small()
        original = Context.unit
        def stop(context, name, *args, **kwargs):
            if context.stage.id == "S09" and name == "scan-chr2":
                raise KeyboardInterrupt
            return original(context, name, *args, **kwargs)
        with patch.object(Context, "unit", stop):
            runner, _ = self.run_pipeline(path, code=130)
        self.assertEqual(runner.state["stages"]["S09"]["state"], "interrupted")
        self.assertFalse((path.parent / "output/cenp_b_analysis.json").exists())
        original_scan = scan.scan_chromosome
        names = []
        def observed(name, *args, **kwargs):
            names.append(name)
            return original_scan(name, *args, **kwargs)
        def stop_tables(context, name, *args, **kwargs):
            if context.stage.id == "S09" and name == "tables":
                raise KeyboardInterrupt
            return original(context, name, *args, **kwargs)
        with patch.object(scan, "scan_chromosome", observed), patch.object(Context, "unit", stop_tables):
            self.run_pipeline(path, code=130)
        self.assertEqual(names, ["chr02", "chrM"])
        self.assertFalse((path.parent / "output/cenp_b_analysis.json").exists())
        with patch.object(scan, "scan_chromosome", side_effect=AssertionError("finished chromosomes")):
            self.run_pipeline(path)
        self.assertEqual(len(self.rows(path, "summary")), 3)

    def test_shared_same_new_run_private_equality_and_targeted_corruption_repair(self):
        def demo():
            _, path = create_demo(self.workspace)
            config = rc.load_config(path)
            config["outputs"].update(d3u_tables=False, statistics=False, circos=False)
            config["optional_analyses"]["cenp_b"] = True
            atomic_json(path, config)
            return path
        first = demo()
        runner, _ = self.run_pipeline(first)
        self.assertEqual(runner.state["stages"]["S09"]["storage"], "cache")
        expected = self.tables(first)
        second = demo()
        with patch.object(scan, "scan_chromosome", side_effect=AssertionError("shared reuse")):
            self.run_pipeline(first)
            self.run_pipeline(second)
        self.assertEqual(self.tables(second), expected)
        private = demo()
        config = rc.load_config(private)
        config["cache"]["mode"] = "off"
        atomic_json(private, config)
        self.run_pipeline(private)
        self.assertEqual(self.tables(private), expected)
        item = next(a for a in runner.state["stages"]["S09"]["artifacts"] if a.get("member") == "chr01.csv")
        summary_item = next(a for a in runner.state["stages"]["S09"]["artifacts"]
                            if a.get("artifact_id") == item["artifact_id"] and a.get("member") == "summary.json")
        runner.resolve_artifact(summary_item).write_text("damaged")
        original_scan, names = scan.scan_chromosome, []
        def observed(name, *args, **kwargs):
            names.append(name)
            return original_scan(name, *args, **kwargs)
        with patch.object(scan, "scan_chromosome", observed):
            self.run_pipeline(second)
        self.assertEqual(names, ["chr01"])
        self.assertEqual(self.tables(second), expected)

    def test_annotation_failures_and_boundary_rules(self):
        for bands in ("chr1\t0\t30\tp1\tgneg\n", "chr1\t0\t10\tp1\tacen\nchr1\t20\t30\tq1\tacen\n"):
            path = self.small({"chr1": "N" * 30})
            (path.parent / "input/bands.tsv").write_text(bands)
            runner, events = self.run_pipeline(path, code=1)
            self.assertEqual(runner.state["stages"]["S09"]["state"], "failed")
            self.assertFalse((path.parent / "output/cenp_b_analysis.json").exists())
            failures = [e for e in events if e["stage_id"] == "S09" and e["action"] == "FAILED"]
            self.assertNotIn(str(path.parent), failures[0]["reason"])
        path = self.small({"chr1": HIT + "N" + HIT + "N" + HIT})
        (path.parent / "input/bands.tsv").write_text("chr1\t0\t10\tp1\tgneg\nchr1\t10\t20\tp2\tacen\nchr1\t20\t35\tq1\tacen\nchr1\t35\t53\tq2\tgneg\n")
        self.run_pipeline(path)
        summary = self.rows(path, "summary")[0]
        self.assertEqual((summary["Centromere_Start_Locus"], summary["Centromere_End_Locus"]), ("11", "35"))
        self.assertEqual([r["Centromere_Relation"] for r in self.rows(path, "sites")], ["overlaps_boundary", "inside", "outside"])
        self.assertEqual((summary["Sites_Outside_Centromere"], summary["Sites_Overlapping_Centromere_Boundary"]), ("2", "1"))

    def test_selective_annotation_invalidation_and_unrelated_settings_reuse(self):
        path = self.small({"chr1": HIT + "NNN", "chr2": HIT + "NNN"})
        self.run_pipeline(path)
        config = rc.load_config(path)
        config["analysis"].update(alpha=.01, bin_size_bp=123)
        config["outputs"].update(dpi=72, formats=["png"])
        atomic_json(path, config)
        with patch.object(scan, "scan_chromosome", side_effect=AssertionError("unrelated settings")):
            self.run_pipeline(path)
        (path.parent / "input/bands.tsv").write_text(
            "chr1\t0\t5\tp1\tgneg\nchr1\t5\t20\tq1\tacen\nchr2\t0\t20\tp1\tacen\n")
        original, names = scan.scan_chromosome, []
        def observed(name, *args, **kwargs):
            names.append(name)
            return original(name, *args, **kwargs)
        with patch.object(scan, "scan_chromosome", observed):
            self.run_pipeline(path)
        self.assertEqual(names, ["chr01"])
        self.assertEqual(self.rows(path, "sites")[0]["Centromere_Relation"], "overlaps_boundary")

    def test_parallel_interruption_preserves_published_chromosomes(self):
        path = self.small()
        completed = set()
        def stop(event):
            batch = event.get("d3u_batch")
            if event["stage_id"] == "S09" and batch and batch["phase"] == "chromosomes" and batch["done"]:
                completed.update(w["chromosome"] for w in batch["workers"] if w["status"] == "completed")
                raise KeyboardInterrupt
        self.run_pipeline(path, workers=2, on_event=stop, code=130)
        self.assertTrue(completed)
        self.assertFalse((path.parent / "output/cenp_b_analysis.json").exists())
        original, names = scan.scan_chromosome, []
        def observed(name, *args, **kwargs):
            names.append(name)
            return original(name, *args, **kwargs)
        with patch.object(scan, "scan_chromosome", observed):
            self.run_pipeline(path)
        self.assertFalse({scan.chromosome_name(name) for name in completed}.intersection(names))
        self.assertEqual(len(self.rows(path, "summary")), 3)

    def test_shared_parallel_and_console_hierarchy_with_different_lengths(self):
        from recombination.cli.d3u_progress import D3UConsole
        _, path = create_demo(self.workspace)
        config = rc.load_config(path)
        config["outputs"].update(d3u_tables=False, statistics=False, circos=False)
        atomic_json(path, config)
        runner, events = self.run_pipeline(path, workers=2)
        self.assertEqual(runner.state["stages"]["S09"]["storage"], "cache")
        scanned = [e for e in events if e["stage_id"] == "S09" and e.get("d3u_batch", {}).get("workers")]
        self.assertTrue(scanned)
        event = next(e for e in scanned if any(w.get("sub_total") for w in e["d3u_batch"]["workers"]))
        console = D3UConsole()
        with redirect_stdout(io.StringIO()) as output:
            console.render(event)
        lines = output.getvalue().splitlines()
        self.assertIn("Scanned CENP-B chromosomes", lines[0])
        self.assertTrue(any("Scanned sequence" in line and "bases" in line for line in lines[1:]))
        self.assertNotIn("D3U patterns", output.getvalue())
        self.assertNotIn(str(path.parent), output.getvalue())

    def test_disabled_hides_index_and_does_not_scan(self):
        path = self.small()
        self.run_pipeline(path)
        config = rc.load_config(path)
        config["optional_analyses"]["cenp_b"] = False
        config["outputs"]["d3u_tables"] = True
        atomic_json(path, config)
        with patch.object(scan, "scan_chromosome", side_effect=AssertionError("disabled")):
            runner, _ = self.run_pipeline(path)
        self.assertEqual(runner.state["stages"]["S09"]["state"], "disabled")
        self.assertFalse((path.parent / "output/cenp_b_analysis.json").exists())


def read_index(path):
    return json.loads((path.parent / "output/cenp_b_analysis.json").read_text())


if __name__ == "__main__":
    unittest.main()
