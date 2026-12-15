"""Entry points and data roots must survive source-directory reorganization."""

import subprocess
import sys
import unittest
from pathlib import Path

from recombination.core.project_paths import PROJECT_ROOT


class ProjectLayoutTests(unittest.TestCase):
    def test_application_and_standalone_defaults_use_project_data_root(self):
        from recombination.cli import config_cli
        from recombination.analysis import cenp_b_analysis, cenp_b_plots

        self.assertEqual(PROJECT_ROOT, Path(__file__).resolve().parents[1])
        self.assertEqual(config_cli.PROJECT_ROOT, PROJECT_ROOT)
        self.assertEqual(cenp_b_analysis.DEFAULT_GENOME, PROJECT_ROOT / "input" / "Dataset_31")
        self.assertEqual(cenp_b_analysis.DEFAULT_RESULTS, cenp_b_plots.DEFAULT_RESULTS)

    def test_main_script_works_from_a_different_working_directory(self):
        result = subprocess.run([sys.executable, str(PROJECT_ROOT / "main.py"), "--help"],
                                cwd=PROJECT_ROOT / "tests", capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("--workspace", result.stdout)

    def test_package_entry_points_have_no_stale_root_module_imports(self):
        for module in ("recombination", "recombination.analysis.cenp_b_analysis",
                       "recombination.analysis.cenp_b_plots", "tools.column_eliminator"):
            with self.subTest(module=module):
                result = subprocess.run([sys.executable, "-m", module, "--help"],
                                        cwd=PROJECT_ROOT, capture_output=True, text=True)
                self.assertEqual(result.returncode, 0, result.stderr)
                self.assertIn("usage:", result.stdout)

    def test_base_cli_imports_do_not_require_scientific_dependencies(self):
        # -S omits site-packages: setup/help must still work with only the stdlib.
        result = subprocess.run([sys.executable, "-S", "-m", "recombination", "--help"],
                                cwd=PROJECT_ROOT, capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stderr)


if __name__ == "__main__":
    unittest.main()
