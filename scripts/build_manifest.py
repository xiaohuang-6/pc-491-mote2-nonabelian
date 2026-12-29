#!/usr/bin/env python3
"""Build SHA-256 manifest.json (schema pc-manifest/1) for PC-491."""
import hashlib
import json
import os
import sys

if not __debug__ or sys.flags.optimize != 0:
    raise SystemExit("ERROR: python3 -O / PYTHONOPTIMIZE is refused.")

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    files = {}
    for dp, dns, fns in os.walk(ROOT):
        dns[:] = sorted(d for d in dns if d not in {".git", "__pycache__", "work"})
        for fn in sorted(fns):
            if fn in {"manifest.json", "crosscheck"} or fn.endswith((".pyc", ".pyo", ".o")):
                continue
            full = os.path.join(dp, fn)
            rel = os.path.relpath(full, ROOT).replace(os.sep, "/")
            files[rel] = sha256_file(full)
    manifest = {
        "schema": "pc-manifest/1",
        "problem": "PC-491",
        "hash_algorithm": "sha256",
        "file_count": len(files),
        "files": files,
    }
    out = os.path.join(ROOT, "manifest.json")
    with open(out, "w", encoding="utf-8") as f:
        json.dump(manifest, f, indent=2)
        f.write("\n")
    print(f"MANIFEST OK -> {out} ({len(files)} files)")


if __name__ == "__main__":
    main()
