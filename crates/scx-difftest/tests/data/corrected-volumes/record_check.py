# Checks the model of thread_cov.py against a recorded body of the pin's ladder/06-threads
# (017's operand b31): a wall is a rational quadratic in the angle of 16 arcs a turn, `python3
# record_check.py 017-external-m10-chamfered-tip.bodies.json.gz`.  Prints, for the sixth arc, the
# axial offset of the root line from the helix against P a sin(x) / (2 pi sin(a)) - P x / (2 pi).
import gzip, json, sys
from math import pi, atan2, hypot, sin

def find_span(knots, deg, u):
    n = len(knots) - deg - 1
    if u >= knots[n]:
        return n - 1
    lo, hi = deg, n
    while hi - lo > 1:
        m = (lo + hi) // 2
        if u < knots[m]:
            hi = m
        else:
            lo = m
    return lo

def basis(knots, deg, span, u):
    N = [1.0]
    left = [0.0] * (deg + 1)
    right = [0.0] * (deg + 1)
    for j in range(1, deg + 1):
        left[j] = u - knots[span + 1 - j]
        right[j] = knots[span + j] - u
        saved = 0.0
        new = []
        for r in range(j):
            d = right[r + 1] + left[j - r]
            t = N[r] / d if d else 0.0
            new.append(saved + right[r + 1] * t)
            saved = left[j - r] * t
        new.append(saved)
        N = new
    return N

def point(knots, H, u):
    span = find_span(knots, 2, u)
    N = basis(knots, 2, span, u)
    acc = [0.0] * 4
    for k in range(3):
        for c in range(4):
            acc[c] += N[k] * H[span - 2 + k][c]
    return acc[0] / acc[3], acc[1] / acc[3], acc[2] / acc[3]

P = 1.5
D = 2 * pi / 16
a = D / 2
rec = json.load(gzip.open(sys.argv[1]))
face = rec["b31"]["faces"][24]["surface"]       # a wall: columns 0 the root line (r 4.188101), 1 the crest
knots = face["u_knots"]
col = [[p[0][i] for i in range(4)] for p in face["homogeneous"]]
for frac in (0.1, 0.25, 0.5, 0.75, 0.9):
    u = knots[0] + (3 + frac) * D
    X, Y, Z = point(knots, col, u)
    th = atan2(Y, X) + 3 * pi / 2
    while th - u > pi:
        th -= 2 * pi
    while th - u < -pi:
        th += 2 * pi
    x = th - (knots[0] + 3.5 * D)
    data = Z - P * th / (2 * pi) + 1.6875
    model = P / (2 * pi) * (a * sin(x) / sin(a) - x)
    print("x %+.6f  record %+.16e  model %+.16e  r %.6f" % (x, data, model, hypot(X, Y)))
