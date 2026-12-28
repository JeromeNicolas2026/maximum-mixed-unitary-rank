"""Verify the archive and replay the starting ranks and triangle extensions."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from difflib import unified_diff
from hashlib import sha256
import os
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent

# (working directory, argument vector, reference file)
MAIN = [
    ("rank5", ["verify.py"], "expected.txt"),
    ("rank7", ["verifier.py"], "sortie.txt"),
    ("bases/rank8", ["verifier.py"], "verif.txt"),
    ("bases/rank9", ["verifier.py"], "sortie.txt"),
    ("bases/rank10", ["verifier.py"], "verif.txt"),
] + [
    ("extension", ["etendre.py", str(r), f"../bases/rank{r}"], f"ext{r}.txt")
    for r in (8, 9, 10)
]

SECONDARY = [
    ("rank7", ["controle.py"], "controle.txt"),
    ("bases/rank8", ["extension.py"], "extension.txt"),
    ("bases/rank8", ["contre_epreuve.py"], "contre_epreuve.txt"),
    ("bases/rank9", ["controle.py"], "controle.txt"),
    ("bases/rank10", ["contre_epreuve.py"], "contre_epreuve.txt"),
]


def verify_hashes():
    entries = (ROOT / "SHA256SUMS").read_text(encoding="utf-8").splitlines()
    verified = set()
    for entry in entries:
        digest, name = entry.split("  ", 1)
        path = (ROOT / name).resolve()
        if path in verified or not path.is_relative_to(ROOT):
            raise ValueError(f"Bad manifest entry {name}")
        if sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError(f"SHA-256 mismatch for {name}")
        verified.add(path)
    if not verified:
        raise ValueError("Empty manifest")
    print(f"SHA-256 verified for {len(verified)} files.", flush=True)


def run(job):
    folder, argv, reference = job
    directory = ROOT / folder
    env = dict(os.environ, PYTHONIOENCODING="utf-8", PYTHONUTF8="1",
               PYTHONHASHSEED="0", OPENBLAS_NUM_THREADS="1")
    env["PYTHONPATH"] = str(directory)
    heading = f"{folder}/{' '.join(argv)}"
    proc = subprocess.run([sys.executable, "-B", *argv], cwd=directory,
                          env=env, capture_output=True, check=False)
    if proc.returncode:
        return False, (f"{heading} exited with code {proc.returncode}\n"
                       + proc.stdout.decode("utf-8", errors="replace")
                       + proc.stderr.decode("utf-8", errors="replace"))
    expected = (directory / reference).read_bytes()
    if proc.stdout != expected:
        # Keep the byte comparison strict even if only line endings differ.
        before, after = [b.decode("utf-8", errors="replace").splitlines(True)
                         for b in (expected, proc.stdout)]
        diff = "".join(unified_diff(before, after, f"{folder}/{reference}", "stdout"))
        return False, f"{heading} output mismatch\n{diff}"
    return True, f"{heading} verified, output identical."


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--hashes", action="store_true", help="Only check the SHA-256 manifest.")
    mode.add_argument("--secondary", action="store_true", help="Only the five secondary computations.")
    mode.add_argument("--all", action="store_true", help="All thirteen computations in the main runner.")
    parser.add_argument("--jobs", type=int, default=1, help="Number of simultaneous subprocesses (default 1).")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions by disabling Python optimization.")
    if args.jobs < 1:
        parser.error("--jobs must be positive")
    verify_hashes()
    if args.hashes:
        return 0
    queue = MAIN + SECONDARY if args.all else (SECONDARY if args.secondary else MAIN)
    passed = 0
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        for ok, message in pool.map(run, queue):
            print(message, flush=True)
            passed += int(ok)
    print(f"{passed} of {len(queue)} outputs matched byte for byte.")
    return int(passed != len(queue))


if __name__ == "__main__":
    sys.exit(main())
