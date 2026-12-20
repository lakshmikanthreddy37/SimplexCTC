"""SHA-256 manifest generation and verification for the release tree."""

from __future__ import annotations

import argparse
import hashlib
import sys
from pathlib import Path

EXCLUDE_DIRS = {".git", "__pycache__", ".venv", ".pytest_cache", "results/reproduced"}
EXCLUDE_SUFFIXES = {".pyc", ".pyo"}
EXCLUDE_FILES = {"SHA256SUMS.txt", ".DS_Store"}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def iter_published(root: Path):
    root = root.resolve()
    for path in sorted(root.rglob("*")):
        if not path.is_file():
            continue
        rel = path.relative_to(root).as_posix()
        parts = set(rel.split("/"))
        if parts & {".git", "__pycache__", ".venv", ".pytest_cache"}:
            continue
        if rel.startswith("results/reproduced/"):
            continue
        if path.name in EXCLUDE_FILES or path.suffix in EXCLUDE_SUFFIXES:
            continue
        yield path, rel


def build_manifest(root: Path) -> list[str]:
    lines = [f"{sha256_file(path)}  {rel}" for path, rel in iter_published(root)]
    lines.sort(key=lambda line: line.split("  ", 1)[1])
    return lines


def write_manifest(root: Path) -> tuple[Path, int]:
    root = root.resolve()
    lines = build_manifest(root)
    out = root / "SHA256SUMS.txt"
    out.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return out, len(lines)


def verify_manifest(root: Path, manifest: Path | None = None) -> tuple[bool, list[str]]:
    root = root.resolve()
    manifest = manifest or (root / "SHA256SUMS.txt")
    if not manifest.is_file():
        return False, [f"missing manifest: {manifest}"]
    errors: list[str] = []
    seen: set[str] = set()
    for line in manifest.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        digest, rel = line.split("  ", 1)
        seen.add(rel)
        path = root / rel
        if not path.is_file():
            errors.append(f"missing: {rel}")
        elif sha256_file(path) != digest:
            errors.append(f"hash mismatch: {rel}")
    expected = {rel for _, rel in iter_published(root)}
    for rel in sorted(expected - seen):
        errors.append(f"not listed: {rel}")
    for rel in sorted(seen - expected):
        errors.append(f"stale entry: {rel}")
    return not errors, errors


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Generate or verify SHA256SUMS.txt")
    ap.add_argument("--root", default=".", help="release root (default: current directory)")
    ap.add_argument("--check", action="store_true", help="verify instead of writing")
    args = ap.parse_args(argv)
    root = Path(args.root)
    if args.check:
        ok, errors = verify_manifest(root)
        for error in errors:
            print(error, file=sys.stderr)
        print(f"SHA256SUMS verification: {'PASS' if ok else 'FAIL'}")
        return 0 if ok else 1
    out, count = write_manifest(root)
    print(f"wrote {out} ({count} entries)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
