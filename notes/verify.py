"""Replay the three dated spectral checks without modifying the checkout."""

import hashlib
import json
import subprocess
import sys
from fractions import Fraction as Q
from pathlib import Path

ROOT = Path(__file__).resolve().parent
CHECKS = ROOT.parent / "supplement" / "new_checks"
INPUT_SHA = "9ee85aac0879d51231bed3a68afbafabcdc98aee59f6806b315dfae0b434a1b9"
MODULES = {
    "verify_exception.py": "d6ee51aeb68129640de774bf4881637aee2764ecdac41aef090d8b08b0924e4b",
    "verify_fixed_metric_example.py": "9b0c1c8f115a2387a70b7f7afbd601bb7173ce35070734796713e47b5c630683",
}


def checked_bytes(path, expected_hash):
    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != expected_hash:
        raise ValueError(f"Input checksum mismatch: {path.name}")
    return data


def compare(date, computed):
    path = ROOT / "certificates" / f"{date}.json"
    expected = json.loads(path.read_bytes())
    if date in ("2026-11-23", "2026-11-30"):
        # The interpreter build string describes the original run.
        del expected["python"]
    if computed != expected:
        fields = [k for k in computed.keys() | expected.keys() if computed.get(k) != expected.get(k)]
        raise ValueError(f"{date} certificate mismatch in {sorted(fields)}")
    print(f"PASS  {date}  Reproduced {path.name}")


def negative_controls(q, result):
    for a in (Q(-7, 3), Q(1, 7), Q(2, 9)):
        for b in (Q(-5, 11), Q(3, 13)):
            x, y = q.I(a), q.I(b)
            for z, exact in ((x + y, a + b), (x * y, a * b), (x / y, a / b)):
                if not Q(z.lo, q.SCALE) <= exact <= Q(z.hi, q.SCALE):
                    raise ArithmeticError("Directed interval failed to enclose the rational result")
    try:
        q.I(1) / q.I(-1, 1)
    except AssertionError:
        pass
    else:
        raise ValueError("Accepted an interval denominator containing zero")
    try:
        q.check_norm(1 + Q(result["similarity_norm_bound_upper"]))
    except ValueError:
        pass
    else:
        raise ValueError("Accepted an inflated perturbation bound")
    proc = subprocess.run(
        [sys.executable, "-B", "-O", str(ROOT / "verify.py")], capture_output=True, text=True
    )
    if proc.returncode == 0 or "Assertions required" not in proc.stderr:
        raise ValueError("Optimization guard failed")
    print("PASS  18 interval inclusions and rejection of zero divisor, inflated bound and -O")


def main():
    if not __debug__:
        raise SystemExit("Assertions required by the interval proofs. Run without -O or -OO.")
    sys.dont_write_bytecode = True
    for name, digest in MODULES.items():
        checked_bytes(CHECKS / name, digest)
    data = json.loads(checked_bytes(ROOT / "worked_example_results.json", INPUT_SHA))
    sys.path.insert(0, str(CHECKS))
    import parity
    import quantitative
    import weighted

    centre = data["rigorous_evaluation"]
    base = weighted.audit(centre, INPUT_SHA)
    compare("2026-11-23", base)
    compare("2026-11-30", parity.audit())
    result = quantitative.certify(centre, base)
    compare("2026-12-07", result)
    negative_controls(quantitative, result)


if __name__ == "__main__":
    main()
