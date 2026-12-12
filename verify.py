"""Check the distributed research files and replay the four-cube calculations."""

import argparse
import hashlib
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent


def check_manifest(directory):
    """Read paths relative to the directory that owns each manifest."""
    manifest = directory / "SHA256SUMS.txt"
    entries = set()
    for line in manifest.read_text(encoding="utf-8").splitlines():
        digest, name = line.split("  ", 1)
        path = (directory / name).resolve()
        if not path.is_relative_to(directory) or path in entries or path == manifest:
            raise ValueError(f"Invalid or duplicate path in {manifest}: {name}")
        if not path.is_file() or hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError(f"Missing or altered file: {path.relative_to(ROOT)}")
        entries.add(path)
    if not entries:
        raise ValueError(f"Empty manifest: {manifest}")
    print(f"PASS {manifest.relative_to(ROOT)} ({len(entries)} files)", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--checksums-only", action="store_true", help="verify file hashes and exit")
    mode.add_argument("--baseline", action="store_true", help="include inherited verification")
    mode.add_argument("--counting", action="store_true", help="include baseline and full counting replay")
    args = parser.parse_args()
    if not __debug__:
        parser.error("The interval checks require assertions. Disable -O and PYTHONOPTIMIZE.")
    for directory in (ROOT, ROOT / "supplement", ROOT / "archive" / "v0.13"):
        check_manifest(directory)
    if args.checksums_only:
        return

    extra = []
    if args.counting:
        extra.append("--counting")
    elif args.baseline:
        extra.append("--baseline")
    for folder, flags in (("supplement", extra), ("notes", [])):
        print(f"Running {folder}/verify.py", flush=True)
        subprocess.run([sys.executable, "-B", "verify.py", *flags], cwd=ROOT / folder, check=True)
    print("PASS All requested calculations completed.")


if __name__ == "__main__":
    main()
