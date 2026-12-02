"""Tests for scripts/stage_wheel_data.py (run: python -I -m unittest discover -s scripts -p test_stage_wheel_data.py)."""
import hashlib
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import stage_wheel_data as swd  # noqa: E402


class StageWheelData(unittest.TestCase):
    def setUp(self):
        (swd.ROOT / "target").mkdir(exist_ok=True)
        self.tmp = Path(tempfile.mkdtemp(prefix="wheel-data-test-", dir=swd.ROOT / "target"))
        self.out = self.tmp / "wheel-data"

    def tearDown(self):
        import shutil

        shutil.rmtree(self.tmp, ignore_errors=True)

    @unittest.skipUnless(swd.HELPER.is_file(), "netpow32.exe not built (tools/netpow/build_netpow32.py)")
    def test_windows_stages_the_pinned_helper(self):
        (self.out / "scripts").mkdir(parents=True)
        (self.out / "scripts" / "stale.txt").write_text("old")
        staged = swd.stage(self.out, windows=True)
        self.assertEqual([p.name for p in staged], ["netpow32.exe"])
        self.assertEqual(sorted(p.name for p in (self.out / "scripts").iterdir()), ["netpow32.exe"])
        pinned = swd.DIGEST.read_text(encoding="utf-8").strip()
        self.assertEqual(hashlib.sha256(staged[0].read_bytes()).hexdigest(), pinned)

    def test_other_platforms_stage_nothing(self):
        (self.out / "scripts").mkdir(parents=True)
        (self.out / "scripts" / "stale.txt").write_text("old")
        self.assertEqual(swd.stage(self.out, windows=False), [])
        self.assertTrue(self.out.is_dir())
        self.assertEqual(list(self.out.iterdir()), [])

    def test_windows_refuses_without_a_built_helper(self):
        saved = swd.HELPER
        swd.HELPER = self.tmp / "missing" / "netpow32.exe"
        try:
            with self.assertRaises(SystemExit):
                swd.stage(self.out, windows=True)
        finally:
            swd.HELPER = saved

    def test_refuses_to_replace_a_directory_outside_target(self):
        outside = Path(tempfile.mkdtemp(prefix="wheel-data-outside-"))
        try:
            with self.assertRaises(SystemExit):
                swd.stage(outside, windows=False)
            self.assertTrue(outside.is_dir())
        finally:
            outside.rmdir()


if __name__ == "__main__":
    unittest.main()
