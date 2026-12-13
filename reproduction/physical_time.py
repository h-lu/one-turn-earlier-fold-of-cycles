#!/usr/bin/env python3
"""Independent interval spot checks in physical time (optional python-flint).

No angular transformation, variational code, equilibrium-centered radius,
fixed-point C++ arithmetic or candidate peak times are used.  This is a
pointwise cross-check, not the proof over the continuum of rates.
"""
import sys
from pathlib import Path
from flint import arb as Ball, ctx

ctx.prec = 672
K, ALPHA, BETA, MU = map(Ball, (".975", ".195", ".162", ".2"))
STEP = Ball(1)/32
UNIT = Ball(0).union(Ball(1))
DEGREE = 104
GATE = Ball("1.295492756559226")


def check(ok, why):
    if not ok:
        raise ArithmeticError(why)


def field(p, eps):
    # Store X-1 to avoid large wrapping in the cubic. Here z is the original
    # (negative) variable, not b. (1+u)(1-u^2) is X^2(2-X).
    u, y, z = p
    return (K*(1+u)*(1-u*u)-y-10*z,
            (1+u)**2-y,
            eps*(ALPHA*(1+u)-BETA-MU*z))


def series(p, eps, n):
    u, y, z = p
    x, y, z = [1+u], [y], [z]
    factor = []
    for j in range(n):
        # q is the coefficient of X^2, factor[j] that of 1-(X-1)^2.
        if j == 0:
            q = x[0]*x[0]
            factor.append(1-u*u)
        else:
            rest = 2*sum((x[i]*x[j-i] for i in range(1, (j+1)//2)), Ball(0))
            if j % 2 == 0:
                rest += x[j//2]**2
            q = 2*x[0]*x[j]+rest
            factor.append(-2*u*x[j]-rest)
        dx = K*sum(x[i]*factor[j-i] for i in range(j+1))-y[j]-10*z[j]
        dz = eps*(ALPHA*x[j]-MU*z[j]-(BETA if j == 0 else 0))
        h = STEP/(j+1)
        x.append(h*dx)
        y.append(h*(q-y[j]))
        z.append(h*dz)
    x[0] = u
    return x, y, z


def at(poly, s):
    value = poly[-1]
    for a in reversed(poly[:-1]):
        value = a+s*value
    return value


def cell(p, eps, n):
    pad = (".04", ".07", ".0000002")
    trial = tuple(v+Ball(0, d) for v, d in zip(p, pad))
    check(all(a.contains_interior(v+STEP*UNIT*f)
              for a, v, f in zip(trial, p, field(trial, eps))), "Picard box")
    poly = series(p, eps, n)
    for coeff, over in zip(poly, series(trial, eps, n+1)):
        coeff.append(over[-1])
    return tuple(sum(coeff) for coeff in poly), poly


def extremum(p, end, polynomials, eps):
    def point(s):
        return tuple(at(coeff, s) for coeff in polynomials)

    def acceleration(state):
        v, dy, dz = field(state, eps)
        x = 1+state[0]
        return (4*K-3*K*x)*x*v-dy-10*dz

    tube = point(UNIT)
    if not field(tube, eps)[0].contains(0):
        return None
    a = acceleration(tube)
    check(not a.contains(0), "undecided orientation")
    left, right = field(p, eps)[0], field(end, eps)[0]
    check(not left.contains(0) and not right.contains(0), "endpoint event")
    if left*right > 0:
        return None
    check(left*right < 0, "event not bracketed")
    s = UNIT
    for _ in range(9):
        m = s.mid()
        d = STEP*acceleration(point(s))
        check(not d.contains(0), "event derivative")
        s = s.intersection(m-field(point(m), eps)[0]/d)
    state = point(s)
    check(field(state, eps)[0].contains(0), "event residual")
    check(s.rad() < Ball("1e-21"), "wide event time")
    return (a < 0), s, state


def inside(data, key, value):
    lo, hi = data[key]
    check(lo < value < hi, f"{key} not strictly inside printed enclosure")


def moving(E, data):
    eps = Ball("1e-6")*Ball(E)
    z0 = Ball("-0.0020590931030609115")
    p = (Ball("1.2956341805349536")-1, Ball("1.173427335243638"), z0)
    check(field(p, eps)[0] < 0, "release was not descending")
    peaks, troughs, first = 0, 0, None
    for _ in range(3500):
        end, polys = cell(p, eps, DEGREE)
        event = extremum(p, end, polys, eps)
        p = end
        if event is None:
            continue
        maximum, _, (u, _, z) = event
        if not maximum:
            troughs += 1
            continue
        peaks += 1
        check(peaks == troughs, "missed an extremum")
        x = 1+u
        inside(data, f"peak.{peaks}.X", x)
        if x < GATE:
            first = first or peaks
        else:
            check(x > GATE, "ambiguous peak")
        if peaks == 12:
            q12, w12 = GATE-x, (z0-z)/eps
            inside(data, E+".q12", q12)
            inside(data, E+".w12", w12)
            inside(data, E+".b12", -z)
            print(f"E={E}  q12={(GATE-x).str(14)}  z12={z.str(17)}")
        if peaks == 13:
            inside(data, E+".b13", -z)
            qlo, qhi = data[E+".q12"]
            check((first == 12 and qlo > 0) or (first == 13 and qhi < 0),
                  "first peak inconsistent with the angular proof")
            print(f"E={E}  first={first}  z13={z.str(17)}", flush=True)
            w13 = (z0-z)/eps
            inside(data, "family.J", w13-w12)
            return Ball(E), (q12, w12, w13, w13-w12)
    raise ArithmeticError("missing peak 13")


def frozen(sign, name, data):
    b = Ball(".002064092985")+sign*Ball("2e-13")
    x = Ball("1.289344383744")
    p = (x-1, K*x*x*(2-x)+10*b, -b)
    eps = Ball(0)
    check(field(p, eps)[0].contains(0), "not a section point")
    troughs = 0
    for j in range(300):
        end, polys = cell(p, eps, 52)
        if j == 0:
            # The initial condition is an exact maximum by construction.
            tube = tuple(at(coeff, UNIT) for coeff in polys)
            X = 1+tube[0]
            v, dy, dz = field(tube, eps)
            check((4*K-3*K*X)*X*v-dy-10*dz < 0, "not descending")
            event = None
        else:
            event = extremum(p, end, polys, eps)
        p = end
        if event is None:
            continue
        maximum, _, (u, _, _) = event
        if not maximum:
            troughs += 1
            continue
        check(troughs == 1, "wrong frozen turn")
        F = x-(1+u)
        inside(data, "fold."+name+".F", F)
        check(sign*F > 0, "wrong displacement sign")
        print(f"frozen {name}  F={F.str(14)}", flush=True)
        return
    raise ArithmeticError("missing frozen peak")


if __name__ == "__main__":
    path = Path(__file__).with_name("normal.tsv")
    bounds = {}
    for line in path.read_text(encoding="ascii").splitlines():
        if not line.startswith("#"):
            key, lo, hi = line.split()
            bounds[key] = (Ball(lo), Ball(hi))
    frozen(-1, "lo", bounds)
    frozen(1, "hi", bounds)
    rates = ["9.8", "10.2"]
    if "--all" in sys.argv:
        rates += ["9.5", "9.6666", "9.6667", "9.9871", "9.9872"]
    values = [moving(rate, bounds) for rate in sorted(rates, key=Ball)]
    names = ("family.dq12", "family.dw12", "family.dw13", "family.dJ")
    for (e1, a), (e2, b) in zip(values, values[1:]):
        # Every secant must lie in its corresponding derivative bound.
        # This is a pointwise consistency check with no uniform inference.
        for name, x, y in zip(names, a, b):
            inside(bounds, name, (y-x)/(e2-e1))
    print(f"PASS  {len(values)-1} sets of physical-time secant slopes")
    print("PASS  physical-time checks at the listed inputs")
