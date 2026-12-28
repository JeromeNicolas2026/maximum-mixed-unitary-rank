"""Reproduce the optional exact checks, one process at a time."""
from pathlib import Path
import argparse
import os
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
TESTS = {
    "counts": ["counts"],
    "five": ["verify"],
    "base": ["examples", "hauteurs", "verifier", "direct"],
    "rank22": ["hauteurs", "direct", "verifier", "negative_height"],
    "rank23": ["hauteurs", "mineur", "verifier", "direct"],
    "rank24": ["verifier", "direct"],
    "products": ["products"],
    "supplement": ["pairs", "negative"],
    "coupling": ["coupling"],
}

def run():
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--only", nargs="+", choices=TESTS, default=list(TESTS))
    parser.add_argument("--strict", action="store_true", help="Fail if any reference output changes.")
    args = parser.parse_args()
    for folder in args.only:
        subfolder = {"counts": "", "coupling": "", "supplement": "base", "products": "base"}.get(folder, folder)
        directory = ROOT / subfolder
        # Register precisely the directory for this group even if Python
        # omits the script directory from sys.path (PYTHONSAFEPATH=1).
        env = dict(os.environ, PYTHONIOENCODING="utf-8", PYTHONHASHSEED="0",
                   OPENBLAS_NUM_THREADS="1", PYTHONUTF8="1")
        prior = env.get("PYTHONPATH", "")
        env["PYTHONPATH"] = str(directory) + (os.pathsep + prior if prior else "")
        for name in TESTS[folder]:
            source = directory / (name + ".py")
            print(source.relative_to(ROOT), end=" ... ", flush=True)
            out = subprocess.check_output(
                [sys.executable, "-B", source.name], cwd=directory,
                env=env)
            dest = directory / ("expected.txt" if folder == "five" else
                                name + (".out" if folder == "rank24" else ".txt"))
            if not dest.exists() or out != dest.read_bytes():
                print("Assertions passed, compare output with reference")
                print(out.decode("utf-8"))
                if args.strict:
                    raise RuntimeError("Output mismatch")
            else:
                print("verified, output identical", flush=True)

if __name__ == "__main__":
    run()
