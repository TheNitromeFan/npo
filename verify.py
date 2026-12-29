"""Run the repository's arithmetic and record checks, or replay the searches."""
import argparse
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
SIX = ROOT / "npo-6"
SEVEN = ROOT / "npo-7" / "verification"


def run(*args, **kwargs):
    print("+", *args, flush=True)
    return subprocess.run(args, check=True, **kwargs)


def python(script, *args):
    run(sys.executable, "-B", script.name, *args, cwd=script.parent)


def order22(compiler):
    """Build the standalone program outside the tree and compare every line."""
    with tempfile.TemporaryDirectory() as folder:
        executable = Path(folder) / ("verify.exe" if sys.platform == "win32" else "verify")
        run(compiler, "-std=c++17", "-O3", "verify.cpp", "-o", executable, cwd=SIX)
        result = run(executable, cwd=folder, stdout=subprocess.PIPE,
                     stderr=subprocess.STDOUT, text=True, encoding="utf-8")
        print(result.stdout, end="")
        expected = (SIX / "verification.txt").read_text(encoding="utf-8-sig")
        if result.stdout.splitlines() != expected.splitlines():
            raise SystemExit("The order-22 output differs from verification.txt.")
    print("Order-22 transcript reproduced.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("quick", "six", "all"), nargs="?", default="quick",
                        help="quick checks records only, six replays order 22, all also replays order 29")
    parser.add_argument("--compiler", default="g++", help="GNU C++17 compiler executable")
    args = parser.parse_args()
    if sys.version_info < (3, 10):
        parser.error("Python 3.10 or later is required.")
    if not __debug__ or sys.flags.optimize:
        parser.error("Use Python with assertions enabled.")
    previous = SEVEN / "previous"
    for name in ("verify.cpp", "verification.txt"):
        if (SIX / name).read_text(encoding="utf-8-sig") != (previous / name).read_text(encoding="utf-8-sig"):
            raise SystemExit(f"Order-22 copies differ in {name}.")
    if args.mode == "six":
        order22(args.compiler)
        return
    python(ROOT / "npo-5" / "verify.py")
    python(ROOT / "bounds" / "verify_finite.py")
    python(ROOT / "bounds" / "check_eriksson_neps.py")
    if args.mode == "quick":
        python(SEVEN / "verify.py", "records", "examples", "moment")
        print("Arithmetic, examples and stored records passed. No exclusion search was run.")
    else:
        # The archived 'previous' stage runs the same order-22 program.
        python(SEVEN / "verify.py", "all", "--compiler", args.compiler)
        print("All core verification stages passed.")


if __name__ == "__main__":
    main()
