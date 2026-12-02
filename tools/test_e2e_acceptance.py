"""Unit tests for the gate functions of tools/e2e_acceptance.py. No HEC-RAS and no RAS Commander:
python -I -m unittest discover -s tools -p "test_e2e_acceptance.py"   (needs numpy and h5py)
"""
from __future__ import annotations

import importlib.util
import sys
import tempfile
import unittest
from pathlib import Path

import h5py
import numpy as np

_spec = importlib.util.spec_from_file_location("e2e_acceptance", Path(__file__).with_name("e2e_acceptance.py"))
e2e = importlib.util.module_from_spec(_spec)
sys.modules["e2e_acceptance"] = e2e
_spec.loader.exec_module(e2e)


def tables(**over) -> dict:
    t = {k: np.arange(6, dtype=np.float64).reshape(3, 2) for k in e2e.MESH}
    t.update(over)
    return t


class Compare(unittest.TestCase):
    def test_bitwise(self):
        self.assertTrue(e2e.all_identical(e2e.compare(tables(), tables())))
        z = np.zeros((3, 2))
        c = e2e.compare(tables(Perimeter=z), tables(Perimeter=-z))
        self.assertNotEqual(c["Perimeter"], "identical", "-0.0 is not 0.0 bit for bit")
        c = e2e.compare(tables(Perimeter=z), tables(Perimeter=z.astype(np.float32)))
        self.assertTrue(c["Perimeter"].startswith("dtype"))
        b = tables()
        del b["Perimeter"]
        self.assertFalse(e2e.all_identical(e2e.compare(tables(), b)))


class RunDir(unittest.TestCase):
    def test_labels(self):
        for bad in ["", ".", "..", "a/b", "a\\b", "c:x", " x", "../x"]:
            with self.assertRaises(SystemExit, msg=bad):
                e2e.check_label(bad)
        e2e.check_label("m_stored_v2")

    def test_only_own_runs_are_deleted(self):
        with tempfile.TemporaryDirectory() as d:
            root, src = Path(d) / "runs", Path(d) / "src"
            src.mkdir()
            root.mkdir()
            foreign = root / "keep"
            foreign.mkdir()
            (foreign / "data.txt").write_text("x")
            with self.assertRaises(SystemExit):
                e2e.prepare_run_dir(root, "keep", src)
            self.assertTrue((foreign / "data.txt").is_file())
            run = e2e.prepare_run_dir(root, "r1", src)
            (run / "old.txt").write_text("x")
            run = e2e.prepare_run_dir(root, "r1", src)  # own run: replaced
            self.assertFalse((run / "old.txt").exists())
            self.assertTrue((run / e2e.RUN_MARKER).is_file())
            with self.assertRaises(SystemExit):
                e2e.prepare_run_dir(src, "x", src)  # overlaps the source

    def test_run_dir_keeps_mapped_drive_letters(self):
        # resolve() maps a mapped drive to a UNC path; the run directory must keep the path as
        # given (absolute), or Ras.exe gets a UNC project it will not compute (EXP-06).
        from unittest import mock
        with tempfile.TemporaryDirectory() as d:
            root, src = Path(d) / "runs", Path(d) / "src"
            src.mkdir()
            root.mkdir()
            real = Path.resolve
            unc = Path(d).parent / "unc-alias"

            def fake_resolve(self, strict=False):
                r = real(self, strict)
                base = real(Path(d))
                return unc / r.relative_to(base) if r.is_relative_to(base) else r

            with mock.patch.object(Path, "resolve", fake_resolve):
                run = e2e.prepare_run_dir(root, "r1", src)
            self.assertEqual(run, root.absolute() / "r1")
            self.assertTrue((run / e2e.RUN_MARKER).is_file())


class Gates(unittest.TestCase):
    def test_property_tables(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / "g.hdf"
            with h5py.File(p, "w") as f:
                for k in e2e.PROPERTY_TABLES:
                    f.create_dataset(f"Geometry/2D Flow Areas/A/{k}", data=[1])
                f.create_dataset("Geometry/2D Flow Areas/B/Cells Minimum Elevation", data=[1])
            t = e2e.property_tables(p, ["A", "B", "C"])
        self.assertEqual(t["C"], [])
        probs = e2e.tables_problems(["A", "B", "C"], t)
        self.assertEqual(len(probs), 2)
        self.assertEqual(e2e.tables_problems(["A"], t), [])
        self.assertEqual(e2e.tables_problems([], t), ["no expected 2D areas"])

    def test_kept(self):
        same = e2e.compare(tables(), tables())
        ok = {"A": {"identical": e2e.n_identical(same), "detail": same, "locked_after": 1}}
        self.assertEqual(e2e.kept_problems(ok, ["A"], True), [])
        self.assertEqual(len(e2e.kept_problems(ok, ["A"], False)), 1, "lock state must match")
        self.assertEqual(len(e2e.kept_problems(ok, ["A", "B"], True)), 1, "every area compared")
        diff = e2e.compare(tables(), tables(Perimeter=np.ones((3, 2))))
        rebuilt = {"A": {"identical": e2e.n_identical(diff), "detail": diff, "locked_after": 1}}
        self.assertEqual(len(e2e.kept_problems(rebuilt, ["A"], True)), 1)
        self.assertEqual(len(e2e.kept_problems({"A": {"error": "KeyError"}}, ["A"], True)), 1)

    def test_max_ws(self):
        good = {"max_ws": np.array([1.0, 2.0]), "centers": np.zeros((2, 2)), "zmin": np.zeros(2)}
        self.assertEqual(e2e.max_ws_problems({"A": good}, {"A": 2}), [])
        short = dict(good, max_ws=np.array([1.0]))
        self.assertEqual(len(e2e.max_ws_problems({"A": short}, {"A": 2})), 1)
        nan = dict(good, max_ws=np.array([1.0, np.nan]))
        self.assertIn("non-finite", e2e.max_ws_problems({"A": nan}, {"A": 2})[0])
        self.assertEqual(e2e.max_ws_problems({}, {"A": 2}), ["A: no results"])


if __name__ == "__main__":
    unittest.main()
