"""Reproduce the new checks from the exact frozen inputs shipped with this article."""
import argparse
import hashlib
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parent
BASELINE_HASH = "3b1cf7a4660312e5bc16611976585b1260244506959bece56a3a746d38f0e6df"


def run(script, *args):
    print(f"Running {script.name}", flush=True)
    subprocess.run([sys.executable, "-B", str(script), *map(str, args)], check=True, cwd=script.parent)


def verify(baseline, counting):
    archive = ROOT / "Computational_supplement.zip"
    if hashlib.sha256(archive.read_bytes()).hexdigest() != BASELINE_HASH:
        raise ValueError("The archived verification input has changed.")
    with TemporaryDirectory() as working:
        with ZipFile(archive) as source:
            source.extractall(working)
        frozen = Path(working) / "QLC_Computational_Supplement_2_10"
        with ZipFile(frozen / "frozen" / "Computational_supplement_anonymous.zip") as source:
            source.extractall(working)
        release = Path(working) / "qlc_release"
        scripts = ROOT / "new_checks"
        for name in ("verify_balance_dimension", "verify_exception", "check_raw_exception",
                     "check_isometries", "verify_parity_identity", "verify_fixed_metric_example"):
            run(scripts / (name + ".py"))
        for name in ("verify_rigidity", "verify_arc_spectra", "verify_trace_derivative", "check_four_tangents"):
            run(scripts / (name + ".py"), release)
        run(scripts / "crosscheck_walsh.py", release, scripts / "verify_rigidity.py")
        if baseline or counting:
            run(frozen / "verify_revision.py")
        if counting:
            run(release / "reproduce.py", "--output", Path(working) / "counting-results")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline", action="store_true", help="also run the inherited verification driver")
    parser.add_argument("--counting", action="store_true", help="also replay the original counting jobs in both modes")
    args = parser.parse_args()
    verify(args.baseline, args.counting)
    print("All requested checks passed.", flush=True)
