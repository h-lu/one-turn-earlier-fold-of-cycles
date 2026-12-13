#!/usr/bin/env python3
"""Validate and load the boxes for the same-rate comparison in Fig. 3."""
from fractions import Fraction as F
from pathlib import Path
import sys


def insist(ok, why):
    if not ok:
        raise ValueError(why)


def load(path):
    lines = path.read_text(encoding="ascii").splitlines()
    insist(lines[-1] == "# completed", "unfinished contrast run")
    n = int(lines[0].split()[-1])
    insist(n in (96, 128), "unknown angular mesh")
    tab = {key: {} for key in ("b12", "b13", "F12", "F13", "turn")}
    for line in lines[1:-1]:
        key, index, left, right = line.split()
        i = int(index)
        lo, hi = F(left), F(right)
        insist(i not in tab[key] and lo <= hi, "invalid row")
        tab[key][i] = (lo, hi)
    insist(sorted(tab["turn"]) == list(range(4*n)), "angular cover")
    for lo, hi in tab["turn"].values():
        insist(hi-lo < F("4.3e-8"), "turn box width")
        insist(F("-1.32e-6") < lo <= hi < F("1.01e-6"), "turn ordinate range")
    bf = F(".002064092985")
    for peak in ("12", "13"):
        lo, hi = tab["b"+peak][0]
        insist(bf-F("5e-7") < lo <= hi < bf+F("5e-7"), "load outside strip")
        cell = 0 if peak == "12" else 4*n-1
        a, b = tab["turn"][cell]
        insist(a < lo-bf-F("2e-13") < hi-bf+F("2e-13") < b, "turn endpoint")
        curves = tab["F"+peak]
        insist(sorted(curves) == list(range(-8, 16)), "abscissae")
        for lo, hi in curves.values():
            # Classical interpolation bound using the derivative test
            # F_xx < 7.2 verified over the full strip by audit.py.
            err = (hi-lo)/2+F("7.2")*F(".0002")**2/8
            insist(err < F("3.7e-8"), "interpolation error")
    for j in (-4, 10):
        insist(tab["F12"][j][0] > 0, "outside the two roots")
    for j in (-3, 9):
        insist(tab["F12"][j][1] < 0, "between the two roots")
    insist(min(x[0] for x in tab["F13"].values()) > F("2.8e-6"),
           "late frozen displacement")
    return n, tab


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("usage: python3 plot_bounds.py contrast.tsv")
    mesh, _ = load(Path(sys.argv[1]))
    print(f"PASS  {4*mesh} angle boxes and two 24-node displacement graphs")
