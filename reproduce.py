"""Reproduce the finite claims and compare both integer cofactor calculations."""
import argparse
import csv
from pathlib import Path
import subprocess
import sys

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--deep", action="store_true",
                    help="also run a second, slower proof of the compact-interval counts")
args = parser.parse_args()
root = Path(__file__).resolve().parent
if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def check(command, reference):
    output = subprocess.check_output(
        [sys.executable, "-B", *command.split()], cwd=root, text=True)
    lines = output.splitlines()
    if lines != (root/reference).read_text(encoding="ascii").splitlines():
        raise ValueError(f"{command} differs from {reference}")
    print(f"Verified {reference}", flush=True)
    return lines


def cofactor_vectors(lines):
    return [list(map(int, line.split("cofactor vector ")[1].split()))
            for line in lines if "cofactor vector " in line]


check("certify.py", "certificate.txt")
check("verify.py", "verification.txt")
check("simplex.py", "simplex.txt")
check("samples.py", "sample_checks.txt")
data = check("samples.py --csv", "observations.csv")
rows = list(csv.DictReader(data))
assert len(rows) == 32
for name in "AB":
    records = [r for r in rows if r["sample"] == name]
    assert len(records) == 16
    assert len({tuple(r[k] for k in r if k.startswith("at_")) for r in records}) == 16
    assert sum(int(r[k]) for r in records for k in r if k.startswith("uses_")) == 38

first = cofactor_vectors(check("degree.py", "degree.txt"))
second = cofactor_vectors(check("check_degree.py", "degree_check.txt"))
assert len(first) == len(second) == 8
for a, b in zip(first, second):
    assert len(a) == len(b) == 22
    assert a == b or a == [-x for x in b]
print("All eight signed cofactor vectors agree up to overall sign.")
check("hot.py", "hot.txt")
check("cold.py", "cold.txt")
check("exterior.py", "exterior.txt")
check("check_exterior.py", "check_exterior.txt")
check("grids.py", "grids.txt")
check("placements.py", "placements.txt")
check("overlaps.py", "overlaps.txt")
crossings = check("crossings.py", "crossings.txt")
paper = (root/"gibbs_entropy.tex").read_text(encoding="utf-8")
from critical_figure import picture
assert "\n".join(picture()) in paper
print("Verified critical-scale figure against bracket centers.")
for family, line in zip("AB", crossings[1::2]):
    counts = line.split(": ")[1].split()
    assert len(counts) == 22
    assert (r"{\rm " + family + "}&" + "&".join(counts)) in paper

check("directions.py", "directions.txt")
check("check_directions.py", "check_directions.txt")
check("kernel_planes.py", "kernel_planes.txt")
check("projection_costs.py", "projection_costs.txt")
check("hot_tail.py", "hot_tail.txt")
check("cold_tail.py", "cold_tail.txt")
check("check_mixes.py", "check_mixes.txt")
check("folds.py", "folds.txt")

from mixes import ALL
from audit_compact import VECTORS
for name in "AB":
    assert tuple(VECTORS[name]) == ALL[name]
    for v in ALL[name]:
        formula = ""
        for i,k in sorted(v.items()):
            prefix = "-" if k < 0 else "+" if formula else ""
            a = str(abs(k)) if abs(k) != 1 else ""
            formula += prefix + a + "e_" + (str(i) if i<10 else "{%s}" % i)
        assert formula in "".join(paper.split()), formula

print("Checking all 264 compact cells with Arb...", flush=True)
primary = check("regularity.py", "regularity.txt")
for j, family in enumerate("AB"):
    counts = crossings[2*j+1].split(": ")[1].split()
    assert primary[2*j].split(": ")[1].split() == counts
    assert primary[2*j+1].split(": ")[1].split() == ["0"]*len(ALL[family])
if args.deep:
    print("Rechecking on 330 cells by direct determinants...", flush=True)
    audit = check("audit_compact.py", "audit_compact.txt")
    for j,family in enumerate("AB"):
        n = len(ALL[family])
        assert audit[j].split(": ")[1].split() == (
            crossings[2*j+1].split(": ")[1].split() + ["0"]*n)
print("All requested finite checks passed. The proofs require separate mathematical review.")
