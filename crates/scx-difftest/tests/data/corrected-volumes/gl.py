# Gauss-Legendre nodes and a composite rule, in plain Python doubles: no numpy, no kernel.
from math import pi, cos

def gl_nodes(n):
    xs = []
    ws = []
    for i in range(1, n + 1):
        x = cos(pi * (i - 0.25) / (n + 0.5))
        for _ in range(100):
            p0, p1 = 1.0, x
            for k in range(2, n + 1):
                p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
            dp = n * (x * p1 - p0) / (x * x - 1)
            dx = p1 / dp
            x -= dx
            if abs(dx) < 1e-16:
                break
        p0, p1 = 1.0, x
        for k in range(2, n + 1):
            p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
        dp = n * (x * p1 - p0) / (x * x - 1)
        xs.append(x)
        ws.append(2 / ((1 - x * x) * dp * dp))
    return xs, ws

_cache = {}

def gl(f, a, b, n=24, pieces=1):
    """The integral of f over [a, b], `pieces` panels of an n-point rule."""
    if n not in _cache:
        _cache[n] = gl_nodes(n)
    xs, ws = _cache[n]
    tot = 0.0
    h = (b - a) / pieces
    for p in range(pieces):
        lo = a + p * h
        hi = lo + h
        m = 0.5 * (lo + hi)
        r = 0.5 * (hi - lo)
        tot += r * sum(w * f(m + r * x) for x, w in zip(xs, ws))
    return tot
