import hashlib
import json
import tempfile
import unittest
from pathlib import Path

import github_release as gr

ENV = {
    "TAG": "v0.1.0-rc.2",
    "WHEEL_VERSION": "0.1.0rc2",
    "PRERELEASE": "true",
    "GITHUB_SERVER_URL": "https://github.com",
    "GITHUB_REPOSITORY": "owner/repo",
    "GITHUB_SHA": "abc123",
}

CHANGELOG = """# Changelog

## 0.1.0-rc.2

See [repair](docs/mesh-repair.md).

## 0.1.0-rc.1

Older.
"""


def lay_out(root: Path, version: str = "0.1.0rc2") -> None:
    for name in gr.expected_wheels(version):
        path = root / "wheel-artifacts" / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(name.encode())
    (root / "CHANGELOG.md").write_text(CHANGELOG, encoding="utf-8")


class FakeApi:
    def __init__(self):
        self.calls = []

    def json(self, method, path, payload=None):
        self.calls.append((method, path, payload))
        if method == "POST":
            return {"id": 7, "upload_url": "https://uploads.example/r/7/assets{?name,label}"}
        if method == "PATCH":
            return {"html_url": "https://github.com/owner/repo/releases/tag/v0.1.0-rc.2"}
        return {}

    def request(self, method, url, body=None, content_type="application/json"):
        self.calls.append((method, url, content_type))


class ReleaseTests(unittest.TestCase):
    def test_notes_are_the_tag_section_with_pinned_docs_links(self):
        notes = gr.release_notes(CHANGELOG, "v0.1.0-rc.2", "https://github.com/owner/repo", "abc123")
        self.assertEqual(notes, "See [repair](https://github.com/owner/repo/blob/abc123/docs/mesh-repair.md).\n")

    def test_missing_section_is_refused(self):
        with self.assertRaises(SystemExit):
            gr.release_notes(CHANGELOG, "v0.1.0", "u", "s")

    def test_prepare_moves_wheels_and_writes_sums(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            lay_out(root)
            out = [p.name for p in gr.prepare(root, ENV)]
            self.assertEqual(
                out,
                [
                    "SHA256SUMS",
                    "ras_commander_fast_mesh-0.1.0rc2-py3-none-manylinux_2_28_x86_64.whl",
                    "ras_commander_fast_mesh-0.1.0rc2-py3-none-win_amd64.whl",
                ],
            )
            sums = (root / "dist" / "SHA256SUMS").read_text().splitlines()
            wheel = root / "dist" / out[2]
            self.assertIn(f"{hashlib.sha256(wheel.read_bytes()).hexdigest()}  {out[2]}", sums)
            self.assertTrue((root / "release-notes.md").read_text().startswith("See [repair]"))

    def test_prepare_appends_the_reproducible_build_receipt(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            lay_out(root)
            (root / "reproducible-build").mkdir()
            (root / "reproducible-build" / "receipt.md").write_text(
                "# Reproducible release build receipt\n\n- Verdict: **IDENTICAL**\n", encoding="utf-8"
            )
            gr.prepare(root, ENV)
            notes = (root / "release-notes.md").read_text(encoding="utf-8")
            self.assertTrue(notes.startswith("See [repair]"))
            self.assertIn("\n## Reproducible build\n\n- Verdict: **IDENTICAL**\n", notes)
            self.assertNotIn("# Reproducible release build receipt", notes)

    def test_malformed_receipt_is_refused(self):
        with self.assertRaises(SystemExit):
            gr.reproducible_build_section("no heading\n")

    def test_prepare_refuses_unexpected_wheels(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            lay_out(root, version="0.1.0rc1")
            with self.assertRaises(SystemExit):
                gr.prepare(root, ENV)

    def test_publish_verifies_tag_drafts_uploads_then_publishes(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            lay_out(root)
            gr.prepare(root, ENV)
            api = FakeApi()
            url = gr.publish(root, ENV, api)
            self.assertTrue(url.endswith("/v0.1.0-rc.2"))
            methods = [c[0] for c in api.calls]
            self.assertEqual(methods, ["GET", "POST", "POST", "POST", "POST", "PATCH"])
            self.assertEqual(api.calls[0][1], "repos/owner/repo/git/ref/tags/v0.1.0-rc.2")
            created = api.calls[1][2]
            self.assertTrue(created["draft"])
            self.assertTrue(created["prerelease"])
            self.assertEqual(created["tag_name"], "v0.1.0-rc.2")
            self.assertTrue(all(c[1].startswith("https://uploads.example/r/7/assets?name=") for c in api.calls[2:5]))
            self.assertEqual(api.calls[5][2], {"draft": False})

    def test_final_release_is_not_prerelease(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            lay_out(root)
            gr.prepare(root, ENV)
            api = FakeApi()
            gr.publish(root, {**ENV, "PRERELEASE": "false"}, api)
            self.assertFalse(api.calls[1][2]["prerelease"])
            json.dumps(api.calls[1][2])


if __name__ == "__main__":
    unittest.main()
