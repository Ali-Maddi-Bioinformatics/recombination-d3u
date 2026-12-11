"""Portable defaults without spawning workers or processing genomes."""
import unittest
from unittest.mock import patch
from recombination.core import cpu_resources as cpu
from recombination.config import run_config as rc


class CPUDefaultsTests(unittest.TestCase):
    def test_capacity_minus_one_and_minimum(self):
        for capacity, expected in ((64, 63), (8, 7), (2, 1), (1, 1)):
            with self.subTest(capacity=capacity), patch.object(cpu, "cpu_capacity", return_value=capacity):
                self.assertEqual(cpu.default_workers(), expected)
                self.assertEqual(rc.execution_settings({})["max_workers"], expected)
                config, _ = rc.new_template("workspace")
                self.assertEqual(config["execution"]["max_workers"], expected)

    def test_affinity(self):
        with patch.object(cpu.os, "sched_getaffinity", return_value={1, 3, 5}, create=True):
            self.assertEqual(cpu.default_workers(), 2)

    def test_portable_fallback(self):
        for count, expected in ((8, 7), (1, 1), (None, 1)):
            with self.subTest(count=count), patch.object(cpu.os, "sched_getaffinity", side_effect=OSError, create=True), patch.object(cpu.os, "process_cpu_count", return_value=count, create=True):
                self.assertEqual(cpu.default_workers(), expected)

    def test_saved_settings_preserved(self):
        with patch.object(cpu, "cpu_capacity", return_value=64):
            self.assertEqual(rc.execution_settings({"execution": {"max_workers": 2}})["max_workers"], 2)
