#!/usr/bin/env python3
"""Read outward TSV bounds. Check the paper's inequalities with rational arithmetic.

There is no ODE solver here. A fresh proof run must first generate the input
with enclose.cpp. The archived files allow a quick check of the deductions.
"""
from fractions import Fraction as F
from pathlib import Path
import sys


def check(ok, message):
    if not ok:
        raise ArithmeticError(message)


def read(path):
    table, counts = {}, {}
    lines = path.read_text(encoding="ascii").splitlines()
    check(lines[-1] == "# completed", "unfinished run")
    for line in lines:
        if line.startswith("#"):
            fields = line.split()
            if len(fields) == 4 and fields[2] == "cells":
                counts[fields[1]] = int(fields[3])
            continue
        key, left, right = line.split("\t")
        pair = F(left), F(right)
        check(key not in table and pair[0] <= pair[1], key)
        table[key] = pair
    if lines[1] == "# bits 54 degree 12 mesh 96":
        mesh, strips, interiors, inside_mesh = 96, 110, 330, 64
    elif lines[1] == "# bits 56 degree 14 mesh 128":
        mesh, strips, interiors, inside_mesh = 128, 220, 660, 96
    else:
        raise ValueError("unexpected integration settings")
    check(counts == dict(strip=4*mesh*strips, rest=4*inside_mesh*interiors,
                         incoming=48*mesh, last=4*mesh, comparison=4*mesh),
          "incomplete cell counts")
    return table


def audit(path):
    table = read(path)

    def within(key, left, right):
        a, b = table[key]
        check(F(left) < a <= b < F(right), f"{key}: outside ({left},{right})")

    b_ref = F(".002064092985")
    b_unc = F("2e-13")
    b0 = F(".0020590931030609115")
    gate = F("1.295492756559226")
    c_lo, c_hi = F(".99570"), F(".99572")
    within("eq", c_lo, c_hi)
    within("strip.Px", ".94", "1.04")
    within("strip.Fb", 15, 18)
    within("strip.Fxx", "2.7", "7.2")
    within("strip.Xout", "1.2849", "1.296")
    within("strip.T", "7.96", "8.31")
    within("strip.r", ".27", ".63")
    within("strip.den", ".16", "1.72")
    within("fold.lo.F", "-4.5e-12", "-2.5e-12")
    within("fold.hi.F", "2.5e-12", "4.5e-12")
    within("fold.box.Fx", "-1.4e-9", "1.4e-9")

    # For each b in the narrow bracket the minimum is interior, within
    # 10^-9 of the reference section coordinate. At the upper b the
    # quadratic lower support remains positive at its vertex.
    x0 = F("1.29")-F("1.289344383744")
    k, slope = F("2.7"), F("1.4e-9")
    check(slope/k < F("1e-9"), "location of minimum")
    check(F("2.5e-12") > slope**2/(2*k), "upper minimum")
    d0 = F("5e-7")
    check(d0+b_unc < F("5.01e-7"), "strip included in load cover")
    check(min(x0+F(".003"), F(".004")-x0)-F("1e-9") > F(".00334"),
          "exterior distance")
    check(k/2*F(".00334")**2-18*d0 > F("6e-6"), "exterior margin")
    within("rest.derivative", ".93", ".97")
    within("rest.increment", "-.0052", "-.000015")
    within("rest.T", "6.25", "8.01")
    within("rest.den", ".17", "1.70")
    check(c_hi < F("1.2849") and F("1.2855")-c_lo < F(".29"), "exit radius")

    # The release is given in the original voltage and gating coordinates.
    X0, Y0 = F("1.2956341805349536"), F("1.173427335243638")
    speed = X0**2*(F("1.95")-F(".975")*X0) + 10*b0-Y0
    cut = -speed/(X0-F(".8")-speed)
    for label, exact in (("release.speed", speed), ("release.cut", cut)):
        check(table[label][0] <= exact <= table[label][1], label)
    within("release.speed", "-5e-11", "-4.9e-11")
    within("release.cut", "1e-10", "1.01e-10")
    for region in ("incoming", "last", "comparison"):
        within(region+".den", ".10", ".53")
        within(region+".r", ".25", ".74")
    within("incoming.T", "8.28", "8.30")
    within("last.T", "8.279", "8.282")
    within("incoming.second", "-.11", ".562")
    within("last.second", ".36", ".61")
    within("comparison.second", ".36", ".61")
    check(F(".002") < b0-F("10.2e-6")*F(".11") and
          b0+F("10.2e-6")*F(".61") < F(".0021"), "angular patch loads")
    check(F(".162")-F(".195")*F("1.293") < F("-.09") and
          F(".162")-F(".195")*F(".8")-F(".2")*F(".0021") > 0, "local drift signs")
    for j in range(1, 12):
        within(f"peak.{j}.X", "1.295536", "1.29570")
    within("prior.X", "1.295536", "1.29570")
    within("peak.12.X", "1.295492", "1.295494")
    within("peak.13.X", "1.295442", "1.295447")
    within("peak.12.w", ".47832", ".47843")
    within("peak.13.w", ".51721", ".51728")
    within("family.dw12", ".000143", ".000151")
    within("family.dw13", ".000081", ".000092")
    within("family.dq12", "1.4e-6", "1.7e-6")
    within("family.q13", "46e-6", "51e-6")
    within("family.J", ".03884", ".03890")
    within("family.dJ", "-.00007", "-.00005")
    within("9.5.w12", ".47832209", ".47832210")
    within("9.8.q12", "-2.92e-7", "-2.91e-7")
    within("10.2.q12", "3.33e-7", "3.34e-7")
    within("9.9871.q12", "-1.2e-10", "-1e-10")
    within("9.9872.q12", "4e-11", "6e-11")
    within("9.6666.b13", ".002064092965", ".002064092966")
    within("9.6667.b13", ".002064093017", ".002064093018")
    within("9.8.b13", ".002064162077", ".002064162078")
    within("10.2.b12", ".002063973039", ".002063973040")
    check(table["9.6666.b13"][1] < b_ref-b_unc < b_ref+b_unc <
          table["9.6667.b13"][0], "continuous crossing bracket")

    # Perturbation estimates require only the amplitude of the input.
    within("comparison.err_r", 0, "1.2e-6")
    within("comparison.err_w", 0, ".0027")
    within("comparison.trial_r", 0, ".0000043")
    within("comparison.trial_w", 0, ".0053")
    within("last.at_side3", ".6004", ".6006")
    threshold = F(".00206485")
    check(b0+F("10.2e-6")*F(".562") < threshold <
          b0+F("9.8e-6")*(F(".6004")-F(".0053")), "feedback support")
    move = F("2.5e-7")
    check(gate+move < F("1.295536"), "early peak exclusions")
    check(table["9.8.q12"][1]+move < 0 < table["10.2.q12"][0]-move, "gate signs")
    check(F("46e-6")-F("1.2e-6")-move > F("44e-6"), "later peak qualifies")
    check(move/F("1.4e-6") < F(".179"), "switch motion")
    check(F("1.293") < F("1.295442")-F("1.2e-6") <
          F("1.295494")+F("1.2e-6") < F("1.296"), "inlet")
    min_b = b0+F("9.5e-6")*F(".47832")
    max_b = b0+F("10.2e-6")*(F(".51728")+F(".0027"))
    check(F(".47843") < F(".51721")-F(".0027"), "ordered w bounds")
    check(max(b_ref-min_b, max_b-b_ref)+b_unc < F("4.6e-7"), "admissibility")

    # The two load signs at the switching parameter are conclusions.
    # Use only the anchor, earlier derivative, and one-turn integral here.
    C = (b_ref-b0)*10**6
    C_lo, C_hi = C-b_unc*10**6, C+b_unc*10**6
    check(F("4.9998817") < C_lo < C_hi < F("4.9998822"), "release offset")
    Blo, Bhi = F(".0479"), F(".048")
    Vlo, Vhi = F(".048"), F(".056")
    Jlo, Jhi = F(".036"), F(".042")
    check(Blo < C_lo/F("9.5")-F(".47832210") and
          C_hi/F("9.5")-F(".47832209") < Bhi, "B")
    check(Vlo < C_lo/F("10.2")**2+F(".000143") and
          C_hi/F("9.5")**2+F(".000151") < Vhi, "V")
    check(Jlo < F(".03884")-F(".0027") and F(".03890")+F(".0027") < Jhi, "J")
    minus = Blo-Vhi*F(".7")
    plus = Jlo+Vlo*F(".3")-Bhi
    check(minus == F(".0087") and plus == F(".0024"), "switch margins")
    check(Blo > Jhi and Vlo-F(".00007") > 0, "optional crossing (uniqueness at R=0)")
    check(F("9.9871")*F(".03884") > F(".387") and
          F("9.9872")*F(".03890") < F(".389"), "load jump")
    print(f"PASS  {path.name}  |  frozen strip, rest, 13 peaks, feedback, margins")


if __name__ == "__main__":
    if len(sys.argv) < 2:
        raise SystemExit("usage: python3 audit.py file.tsv [file.tsv ...]")
    for arg in sys.argv[1:]:
        audit(Path(arg))
