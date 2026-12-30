"""Reproduce the finite tests. Theorems and comparison assumptions require separate review."""
from pathlib import Path
import argparse
import subprocess
import sys

def run(program, *args):
    print("\n==", program, *args, "==", flush=True)
    subprocess.run([sys.executable, "-B", program, *map(str, args)],
                   cwd=Path(__file__).resolve().parent, check=True)

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    choice = parser.add_mutually_exclusive_group()
    choice.add_argument("--gp", action="store_true", help="also run both interval routines at 140 places")
    choice.add_argument("--full", action="store_true", help="also run the memory-intensive 8600 and 8560 place calculations")
    parser.add_argument("--workers", type=int, default=2, help="number of processes for the E1 sums")
    a = parser.parse_args()
    if a.workers < 1:
        parser.error("workers must be positive")
    for name in ("target_audit", "two_check", "four_cups", "bounds_check", "grid_check"):
        run(name + ".py")
    if a.gp or a.full:
        run("extend_interval.py", 8600 if a.full else 140, 8, a.workers)
        run("many_interval.py", 8560 if a.full else 140, a.workers)
    print("\nAll requested computational checks passed. The three comparison inputs require separate justification.")
