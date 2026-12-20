"""Run the supplementary checks and compare their output with the supplied text files.

Each argument selects one check. With no arguments this runs them all.
A difference of printed digits across software versions is reported separately
from a failed computation. See the main README for versions and interpretation.
"""
import argparse
import difflib
import hashlib
import os
from pathlib import Path
import subprocess
import sys
import tempfile


EXTRA = Path(__file__).resolve().parent
ROOT = EXTRA.parent
REPRODUCE = ROOT / "reproduce"
CHECKS = {
    "derivations": EXTRA / "derivations.txt",
    "alternate": EXTRA / "alternate.txt",
    "crosscheck": REPRODUCE / "crosscheck.txt",
    "check_pairs": REPRODUCE / "check_pairs.txt",
    "position_check": REPRODUCE / "position_check.txt",
    "finite_peak": REPRODUCE / "finite_peak.txt",
    "paths": EXTRA / "paths.txt",
}


def replay(name, destination):
    reference = CHECKS[name]
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1",
               MKL_NUM_THREADS="1", PYTHONDONTWRITEBYTECODE="1")
    # Keep Python assertions enabled in all child processes.
    env.pop("PYTHONOPTIMIZE", None)
    with tempfile.TemporaryDirectory(prefix="duffing-check-") as folder:
        work = Path(folder)
        script = reference.with_suffix(".py")
        print(f"Running {name}.py", flush=True)
        proc = subprocess.run([sys.executable, "-B", str(script)], env=env, cwd=work,
                              stdout=subprocess.PIPE, check=False)
    actual = proc.stdout
    if destination:
        (destination / reference.name).write_bytes(actual)
    if proc.returncode:
        sys.stderr.buffer.write(actual)
        raise SystemExit(f"{name}.py exited with status {proc.returncode}.")
    expected = reference.read_bytes()
    if expected != actual:
        delta = difflib.unified_diff(expected.decode().splitlines(keepends=True),
                                     actual.decode().splitlines(keepends=True),
                                     fromfile=reference.name, tofile="replay")
        sys.stderr.writelines(delta)
        print(f"Different output for {name}.py", flush=True)
        return False
    print(f"Matched {len(actual)} bytes. SHA256 {hashlib.sha256(actual).hexdigest()}",
          flush=True)
    return True


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("checks", nargs="*", metavar="CHECK",
                        help="available checks in default order: " + ", ".join(CHECKS))
    parser.add_argument("--save-to", type=Path, metavar="NEW_DIRECTORY",
                        help="write each raw stdout to a new directory")
    args = parser.parse_args()
    names = args.checks or list(CHECKS)
    for name in names:
        if name not in CHECKS:
            parser.error(f"unknown check {name!r}")
    if len(names) != len(set(names)):
        parser.error("each check can be selected only once")
    if args.save_to:
        if args.save_to.exists():
            parser.error("--save-to needs a new directory")
        args.save_to.mkdir(parents=True)
    differences = [name for name in names if not replay(name, args.save_to)]
    if differences:
        raise SystemExit("Output differences in " + ", ".join(differences))
    print(f"Compared {len(names)} complete outputs.")


if __name__ == "__main__":
    main()
