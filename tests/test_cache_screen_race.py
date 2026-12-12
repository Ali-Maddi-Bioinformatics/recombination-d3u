"""Best-effort Windows screening hints never bypass checksum verification."""

import hashlib
import os
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from recombination.core.shared_cache import SharedCache


@unittest.skipUnless(os.name == "nt", "Windows sharing-violation behavior")
class ScreenRaceTests(unittest.TestCase):
    def test_denied_hint_write_preserves_hash_checks_and_rehashes_on_next_reader(self):
        with tempfile.TemporaryDirectory(dir=Path(__file__).parent) as temporary:
            cache = SharedCache(Path(temporary))
            path = cache.path("objects/test.bin")
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(b"valid")
            item = {"size": 5, "sha256": hashlib.sha256(b"valid").hexdigest()}
            error = PermissionError("Synthetic concurrent screening writer")
            error.winerror = 32
            with patch("recombination.core.pipeline_runner.atomic_json", side_effect=error), patch.object(cache, "hash", wraps=cache.hash) as hasher:
                self.assertTrue(cache._checked_file(path, item))
                self.assertEqual(hasher.call_count, 1)
                cache._remember(path, item)
            reader = SharedCache(Path(temporary))
            with patch.object(reader, "hash", wraps=reader.hash) as hasher:
                self.assertTrue(reader._checked_file(path, item))
                self.assertEqual(hasher.call_count, 1)
            path.write_bytes(b"wrong")
            reader = SharedCache(Path(temporary))
            with patch("recombination.core.pipeline_runner.atomic_json", side_effect=error):
                self.assertFalse(reader._checked_file(path, item))

    def test_other_errors_remain_fatal(self):
        error = PermissionError("Unrelated permission error")
        error.winerror = 123
        with patch("recombination.core.pipeline_runner.atomic_json", side_effect=error), self.assertRaises(PermissionError):
            SharedCache._save_screen(Path("unused.json"), {})
