#!/usr/bin/env python3
"""Optional pointwise derivative audit with Arb in the original fast variables.

At three frozen inputs integrate the physical-time variational equations.
Correct the second derivative at the detected peak for its change of time.
The main proof uses different variables and a fixed angular endpoint.
"""
from pathlib import Path
from flint import arb as B, ctx

ctx.prec = 336
ONE = B(0).union(B(1))
H = B(1)/32
K = B(".975")
N = 56


def check(ok, message):
    if not ok:
        raise ArithmeticError(message)


def field(v, load):
    x, y, p, q, u, w, a, d = v
    slope = K*x*(4-3*x)
    # p,q are the derivatives in the initial voltage; u,w in b.
    # a,d are the full second derivatives in initial voltage at fixed time.
    return (K*x*x*(2-x)-y+10*load, x*x-y,
            slope*p-q, 2*x*p-q, slope*u-w+10, 2*x*u-w,
            slope*a+K*(4-6*x)*p*p-d, 2*x*a+2*p*p-d)


def conv(x, y, j):
    return sum((x[i]*y[j-i] for i in range(j+1)), B(0))


def series(v, load, degree):
    coeff = [[a] for a in v]
    x, y, p, q, u, w, a, d = coeff
    x2, slope, p2 = [], [], []
    for j in range(degree):
        x2.append(conv(x, x, j))
        slope.append(K*(4*x[j]-3*x2[j]))
        p2.append(conv(p, p, j))
        xp = conv(x, p, j)
        xu = conv(x, u, j)
        nonlin = K*(4*p2[j]-6*conv(x, p2, j))
        f = (K*(2*x2[j]-conv(x2, x, j))-y[j]+(10*load if j == 0 else 0),
             x2[j]-y[j], conv(slope, p, j)-q[j], 2*xp-q[j],
             conv(slope, u, j)-w[j]+(10 if j == 0 else 0), 2*xu-w[j],
             conv(slope, a, j)+nonlin-d[j], 2*conv(x, a, j)+2*p2[j]-d[j])
        h = H/(j+1)
        for row, value in zip(coeff, f):
            row.append(h*value)
    return coeff


def cell(v, load):
    tube = v
    for _ in range(24):
        image = tuple(x+H*ONE*f for x, f in zip(v, field(tube, load)))
        if all(t.contains_interior(m) for t, m in zip(tube, image)):
            break
        tube = tuple(a+B(0, a.rad()/2+B("1e-50")) for a in image)
    else:
        raise ArithmeticError("no enclosure")
    poly = series(v, load, N)
    for row, over in zip(poly, series(tube, load, N+1)):
        row.append(over[-1])
    return tuple(sum(row) for row in poly), poly


def dense(poly, t):
    values = []
    for row in poly:
        p = row[-1]
        for x in reversed(row[:-1]):
            p = x+t*p
        values.append(p)
    return tuple(values)


def check_return(start_x, load, expected, tag):
    start_y = K*start_x*start_x*(2-start_x)+10*load
    v = (start_x, start_y, B(1), K*start_x*(4-3*start_x),
         B(0), B(10), B(0), K*(4-6*start_x))
    troughs = 0

    def accel(state):
        x = state[0]
        speed, dy = field(state, load)[:2]
        return K*x*(4-3*x)*speed-dy

    for j in range(300):
        previous = v
        v, poly = cell(previous, load)
        tube = dense(poly, ONE)
        if j == 0:
            check(accel(tube) < 0, "initial peak")
            continue
        if not field(tube, load)[0].contains(0):
            continue
        acc = accel(tube)
        check(not acc.contains(0), "transversality")
        left, right = field(previous, load)[0], field(v, load)[0]
        if left*right > 0:
            continue
        check(left*right < 0, "cell boundary ambiguity")
        if acc > 0:
            troughs += 1
            continue
        check(troughs == 1, "first return")
        s = ONE
        for _ in range(8):
            m = s.mid()
            s = s.intersection(m-field(dense(poly, m), load)[0] /
                               (H*accel(dense(poly, s))))
        state = dense(poly, s)
        speed, _, speed_x = field(state, load)[:3]
        check(speed.contains(0) and s.rad() < B("1e-16"), "peak location")
        # At a peak X_t=0, but its time depends on the initial voltage.
        # d^2 X(T)/dX0^2 = X_aa(T) - X_at(T)^2 / X_tt(T).
        px, fb = state[2], -state[4]
        fxx = -state[6]+speed_x**2/accel(state)
        for name, value in (("strip.Px", px), ("strip.Fb", fb), ("strip.Fxx", fxx)):
            lo, hi = expected[name]
            check(lo < value < hi, name)
        if tag == "center":
            lo, hi = expected["fold.box.Fx"]
            check(lo < px-1 < hi, "near-unit derivative")
        print(f"{tag}  Px={px.str(16)}  Fb={fb.str(16)}  Fxx={fxx.str(16)}",
              flush=True)
        return
    raise ArithmeticError("missing peak")


if __name__ == "__main__":
    data = {}
    file = Path(__file__).with_name("normal.tsv")
    for line in file.read_text(encoding="ascii").splitlines():
        if not line.startswith("#"):
            key, lo, hi = line.split()
            data[key] = (B(lo), B(hi))
    reference = B(".002064092985")
    for x, delta, tag in (("1.289344383744", "0", "center"),
                          ("1.285", "-5.01e-7", "low"),
                          ("1.296", "5.01e-7", "high")):
        check_return(B(x), reference+B(delta), data, tag)
    print("PASS  physical-time derivative checks at three frozen inputs")
