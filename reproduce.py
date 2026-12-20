#!/usr/bin/env python3
"""Offline replay for Period growth and period ratios at a Duffing cusp."""
import argparse
import hashlib
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
SCRIPTS = ROOT / "reproduce"


def build(save, build_log):
    """Compile in a temporary directory. Only the 'pdf' action writes duffing.pdf."""
    command = shutil.which("pdflatex")
    if not command:
        raise SystemExit("pdflatex is required for the PDF step")
    env = dict(os.environ, SOURCE_DATE_EPOCH="1797724800", FORCE_SOURCE_DATE="1", TZ="UTC")
    with tempfile.TemporaryDirectory(prefix="duffing-pdf-") as folder:
        work = Path(folder)
        for name in ("sections", "figures"):
            (work / name).mkdir()
            for path in (ROOT / name).glob("*.tex"):
                shutil.copyfile(path, work / name / path.name)
        shutil.copyfile(ROOT / "duffing.tex", work / "duffing.tex")
        args = [command, "-halt-on-error", "-interaction=nonstopmode",
                "-file-line-error", "-no-shell-escape", "duffing.tex"]
        for _ in range(3):
            ret = subprocess.run(args, cwd=work, env=env, text=True,
                                 stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
            if ret.returncode:
                sys.stderr.write(ret.stdout)
                raise SystemExit(ret.returncode)
        raw_log = (work / "duffing.log").read_bytes()
        if build_log is not None:
            with build_log.open("xb") as stream:
                stream.write(raw_log)
        log = raw_log.decode(errors="replace")
        for line in log.splitlines():
            if re.search(r"Underfull \\[hv]box|pdfTeX warning", line):
                print(line, file=sys.stderr)
        flags = [line for line in log.splitlines() if re.search(
            r"Overfull |Warning:|Missing character|undefined references|multiply defined", line)]
        if flags:
            raise SystemExit("PDF check failed\n" + "\n".join(flags))
        data = (work / "duffing.pdf").read_bytes()
        pages = re.search(r"Output written on duffing.pdf \((\d+) pages", log)
        if not pages or not data.startswith(b"%PDF-"):
            raise SystemExit("Failed to identify the built PDF")
        print(f"Built {pages[1]} pages. SHA256 {hashlib.sha256(data).hexdigest()}")
        out = ROOT / "duffing.pdf"
        if save:
            out.write_bytes(data)
            print("Wrote duffing.pdf")
        elif out.exists():
            if out.read_bytes() == data:
                print("Byte-for-byte match with duffing.pdf")
            else:
                print("Build succeeded. PDF bytes differ (check TeX versions and fonts).")
        else:
            print("No existing PDF. Use 'python3 reproduce.py pdf' to save a copy.")


def run(script, *flags):
    print("\n" + " ".join((script, *flags)), flush=True)
    env = os.environ.copy()
    env.pop("PYTHONOPTIMIZE", None)
    subprocess.run([sys.executable, "-B", str(SCRIPTS / script), *flags],
                   cwd=ROOT, env=env, check=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", nargs="?", default="check",
                        choices=["check", "all", "pdf", "exact", "numeric", "comparison"],
                        help="check = clean PDF build, exact checks and limiting ratio, all adds "
                             "the refined numerical samples, pdf writes duffing.pdf, "
                             "comparison replays Section 8 and Appendix C")
    parser.add_argument("--build-log", type=Path, metavar="NEW_FILE",
                        help="save the complete third-pass pdfTeX log for check, all or pdf")
    args = parser.parse_args()
    builds_pdf = args.action in ("check", "all", "pdf")
    if args.build_log is not None:
        if not builds_pdf:
            parser.error("--build-log requires check, all or pdf")
        path = args.build_log
        if (path.exists() or path.is_symlink() or not path.parent.is_dir()
                or path.resolve() == ROOT / "duffing.pdf"):
            parser.error("--build-log needs a new file in an existing directory")
    if builds_pdf:
        build(args.action == "pdf", args.build_log)
    if args.action in ("check", "all", "exact"):
        run("coefficients.py")
        run("degree.py")
    if args.action in ("check", "all", "exact", "comparison"):
        run("bounds.py")
    if args.action in ("check", "all", "numeric", "comparison"):
        run("universal.py")
        run("ratio_plot.py")
    if args.action in ("all", "numeric"):
        run("turns.py", "--refine")
        run("profiles.py", "--refine")
        run("cycles.py", "--refine")
        run("close.py", "--refine")
        run("vanishing.py", "--refine")
        run("double.py", "--refine")
    if args.action in ("all", "numeric", "comparison"):
        run("pairs.py", "--refine")


if __name__ == "__main__":
    main()

