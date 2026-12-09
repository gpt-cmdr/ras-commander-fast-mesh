"""Prepare and publish the internal GitHub Release for a version tag.

Runs on the CLB self-hosted Linux runner, whose image has no GitHub CLI, so
the release is created through the REST API with the standard library only.

    python .github/scripts/github_release.py prepare   # wheels -> dist/, notes
    python .github/scripts/github_release.py publish   # draft, upload, publish

`prepare` reads TAG, WHEEL_VERSION, GITHUB_SERVER_URL, GITHUB_REPOSITORY and
GITHUB_SHA; `publish` reads TAG, PRERELEASE, GITHUB_REPOSITORY, GH_TOKEN and
optionally GITHUB_API_URL.
"""

from __future__ import annotations

import hashlib
import json
import os
import sys
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

WHEEL_LANES = (
    ("wheel-linux-x86_64", "manylinux_2_28_x86_64"),
    ("wheel-windows-x86_64", "win_amd64"),
)


def expected_wheels(version: str) -> set[str]:
    return {
        f"{lane}/ras_commander_fast_mesh-{version}-py3-none-{platform}.whl"
        for lane, platform in WHEEL_LANES
    }


def release_notes(changelog: str, tag: str, repo_url: str, sha: str) -> str:
    """The CHANGELOG section headed `## <version>`, with docs links pinned to `sha`."""
    heading = f"## {tag[1:]}"
    lines = changelog.splitlines()
    if lines.count(heading) != 1:
        raise SystemExit(f"Expected one changelog section headed {heading!r}")
    start = lines.index(heading) + 1
    end = next((i for i in range(start, len(lines)) if lines[i].startswith("## ")), len(lines))
    notes = "\n".join(lines[start:end]).strip()
    if not notes:
        raise SystemExit(f"Empty changelog section under {heading!r}")
    return notes.replace("](docs/", f"]({repo_url}/blob/{sha}/docs/") + "\n"


def reproducible_build_section(receipt: str) -> str:
    """The reproducible-build receipt (toolchain, command, hashes) as a notes section."""
    lines = receipt.strip().splitlines()
    if not lines or not lines[0].startswith("# "):
        raise SystemExit("Malformed reproducible-build receipt")
    return "\n## Reproducible build\n" + "\n".join(lines[1:]) + "\n"


def prepare(root: Path, env: dict[str, str]) -> list[Path]:
    """Check the downloaded wheels, move them to dist/ and write SHA256SUMS and the notes."""
    expected = expected_wheels(env["WHEEL_VERSION"])
    artifacts = root / "wheel-artifacts"
    found = {p.relative_to(artifacts).as_posix() for p in artifacts.rglob("*") if p.is_file()}
    if found != expected:
        raise SystemExit(f"Unexpected wheel artifacts: expected {sorted(expected)}, found {sorted(found)}")
    dist = root / "dist"
    dist.mkdir()
    wheels = []
    for name in sorted(expected):
        source = artifacts / name
        target = dist / source.name
        source.replace(target)
        wheels.append(target)
    sums = "".join(f"{hashlib.sha256(w.read_bytes()).hexdigest()}  {w.name}\n" for w in wheels)
    (dist / "SHA256SUMS").write_text(sums, encoding="utf-8")
    repo_url = f"{env['GITHUB_SERVER_URL']}/{env['GITHUB_REPOSITORY']}"
    notes = release_notes(
        (root / "CHANGELOG.md").read_text(encoding="utf-8"), env["TAG"], repo_url, env["GITHUB_SHA"]
    )
    receipt = root / "reproducible-build" / "receipt.md"
    if receipt.is_file():
        notes += reproducible_build_section(receipt.read_text(encoding="utf-8"))
    (root / "release-notes.md").write_text(notes, encoding="utf-8")
    return sorted(dist.iterdir(), key=lambda p: p.name)


class Api:
    def __init__(self, token: str, api_url: str = "https://api.github.com"):
        self.token = token
        self.api_url = api_url.rstrip("/")

    def request(self, method: str, url: str, body: bytes | None = None, content_type: str = "application/json"):
        if not url.startswith("https://"):
            url = f"{self.api_url}/{url.lstrip('/')}"
        req = urllib.request.Request(url, data=body, method=method)
        req.add_header("Authorization", f"Bearer {self.token}")
        req.add_header("Accept", "application/vnd.github+json")
        req.add_header("X-GitHub-Api-Version", "2022-11-28")
        if body is not None:
            req.add_header("Content-Type", content_type)
        try:
            with urllib.request.urlopen(req, timeout=300) as resp:
                data = resp.read()
        except urllib.error.HTTPError as exc:
            detail = exc.read().decode("utf-8", "replace")[:2000]
            raise SystemExit(f"{method} {url} failed: HTTP {exc.code}: {detail}") from None
        return json.loads(data) if data else None

    def json(self, method: str, path: str, payload: dict | None = None):
        body = None if payload is None else json.dumps(payload).encode("utf-8")
        return self.request(method, path, body)


def publish(root: Path, env: dict[str, str], api: Api) -> str:
    """Create a draft release for an existing tag, upload dist/*, then publish it."""
    repo, tag = env["GITHUB_REPOSITORY"], env["TAG"]
    # Equivalent of `gh release create --verify-tag`: the tag must already exist.
    api.json("GET", f"repos/{repo}/git/ref/tags/{urllib.parse.quote(tag, safe='')}")
    release = api.json(
        "POST",
        f"repos/{repo}/releases",
        {
            "tag_name": tag,
            "name": tag,
            "body": (root / "release-notes.md").read_text(encoding="utf-8"),
            "draft": True,
            "prerelease": env["PRERELEASE"] == "true",
        },
    )
    upload = release["upload_url"].split("{", 1)[0]
    for asset in sorted((root / "dist").iterdir(), key=lambda p: p.name):
        query = urllib.parse.urlencode({"name": asset.name})
        api.request("POST", f"{upload}?{query}", asset.read_bytes(), "application/octet-stream")
    published = api.json("PATCH", f"repos/{repo}/releases/{release['id']}", {"draft": False})
    return published["html_url"]


def main(argv: list[str]) -> int:
    if len(argv) != 2 or argv[1] not in {"prepare", "publish"}:
        raise SystemExit("usage: github_release.py prepare|publish")
    root, env = Path.cwd(), dict(os.environ)
    if argv[1] == "prepare":
        for path in prepare(root, env):
            print(path.relative_to(root).as_posix())
    else:
        api = Api(env["GH_TOKEN"], env.get("GITHUB_API_URL", "https://api.github.com"))
        print(publish(root, env, api))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
