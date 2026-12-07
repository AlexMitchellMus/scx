# Truth for t_booleans.rs `CORRECTED`: 017-external-m10-chamfered-tip, for the spline body in
# its case file.  The groove of the M10 x 1.5 thread is a screw motion of a fixed section whose
# walls are rational quadratics of 16 arcs a turn: at the angle x from an arc's middle (on the
# helix) a wall stands P a sin(x) / (2 pi sin(a)) along the axis from it, a = pi / 16, where the
# helix has P x / (2 pi) (checked against the record's walls by record_check.py, to 1e-16).
# So at radius r the groove takes the intervals [g(t) + c(r) + k P, + w(r)] of the axis,
# g(t) = P t / 2 pi + the arcs' offset, c = -1.6875 - (r - r1) tan 30, w = P / 4 + 2 (r - r1)
# tan 30 (r1 = 5 - 5 H / 8, the root radius, H = sqrt(3) P / 2; the same for the helix, which
# 001's closed form 1954.24591725 reproduces).  Where the stock's length at r is a multiple of
# P (no chamfer) the groove takes the same length at every angle and the arcs change nothing;
# where the chamfer cuts it short, the length it takes depends on the phase, which the arcs
# bend: exact in the angle, adaptive Gauss-Legendre in r.  `python3 thread_cov.py`.
# No solidcore, no scx.
from math import pi, sin, cos, tan, floor, sqrt
from gl import gl_nodes
P = 1.5
D = 2*pi/16
A_HALF = D/2
TAN30 = tan(pi/6)

def make_g(spline):
    def d(x):
        return (P/(2*pi))*(A_HALF*sin(x)/sin(A_HALF) - x) if spline else 0.0
    def g(th):
        k = floor(th/D); mid = (k+0.5)*D
        return P*th/(2*pi) + d(th-mid)
    def int_g(tha, thb):
        # integral of g over [tha, thb] inside one arc
        k = floor(0.5*(tha+thb)/D); mid = (k+0.5)*D
        xa, xb = tha-mid, thb-mid
        base = P*(thb*thb-tha*tha)/(4*pi)
        if not spline: return base
        F = lambda x: (P/(2*pi))*(-A_HALF*cos(x)/sin(A_HALF) - x*x/2)
        return base + F(xb) - F(xa)
    return g, int_g

def Mfun(y, w):
    j = floor(y/P); rem = y - P*j
    return j*w + min(w, rem)

def I(s, c, w, g, int_g):
    """Integral over theta in [0, 2 pi] of M(s - c - g(theta))."""
    tot = 0.0
    for k in range(16):
        ta, tb = k*D, (k+1)*D
        ya, yb = s - c - g(ta), s - c - g(tb)     # decreasing
        # kink levels in (yb, ya): multiples of P and of P plus w
        levels = []
        j0 = floor(yb/P) - 1
        for j in range(j0, j0+4):
            for L in (j*P, j*P + w):
                if yb < L < ya: levels.append(L)
        levels.sort(reverse=True)
        cuts = [ta]
        for L in levels:
            lo, hi = ta, tb
            for _ in range(70):
                m = 0.5*(lo+hi)
                if s - c - g(m) > L: lo = m
                else: hi = m
            cuts.append(0.5*(lo+hi))
        cuts.append(tb)
        for p in range(len(cuts)-1):
            a_, b_ = cuts[p], cuts[p+1]
            if b_ <= a_: continue
            ym = s - c - g(0.5*(a_+b_))
            j = floor(ym/P); rem = ym - P*j
            if rem < w:
                B = 1.0; A = j*(w-P)
            else:
                B = 0.0; A = (j+1)*w
            tot += (A + B*(s-c))*(b_-a_) - B*int_g(a_, b_)
    return tot

nodes8 = gl_nodes(8); nodes16 = gl_nodes(16)
def quad(f, a, b, tol, depth=0, mind=4):
    def rule(nodes):
        xs, ws = nodes; m = 0.5*(a+b); r = 0.5*(b-a)
        return r*sum(w*f(m+r*x) for x, w in zip(xs, ws))
    c, d = rule(nodes8), rule(nodes16)
    if (abs(c-d) <= tol and depth >= mind) or depth >= 36:
        return d
    m = 0.5*(a+b)
    return quad(f, a, m, tol/2, depth+1, mind) + quad(f, m, b, tol/2, depth+1, mind)

def volume(spline, zb_of, zt_of, stock_volume, r1, rmax, tol=1e-11):
    g, int_g = make_g(spline)
    def f(r):
        w = 0.375 + 2*(r-r1)*TAN30
        c = -1.6875 - (r-r1)*TAN30
        return r*(I(zt_of(r), c, w, g, int_g) - I(zb_of(r), c, w, g, int_g))
    removed = quad(f, r1, rmax, tol)
    return stock_volume - removed


if __name__ == "__main__":
    import sys
    H = 3 ** 0.5 / 2 * P
    r1 = 5 - 5 * H / 8                      # 4.188101183952089, the record's root radius
    stock = pi * 25 * 30
    for spline in (False, True):
        v = volume(spline, lambda r: 0.0, lambda r: 30.0, stock, r1, 5.0)
        print("001", "arcs" if spline else "helix", repr(v), "(the file's 1954.24591725)")
    # 017: the 45 degree chamfers at both ends cut the stock to r_f at z = 0 and z = 30; the
    # record's cone has r_f = 4.0798480084790345 (the file's method has d3 / 2 = 4.07984825)
    rf = float(sys.argv[1]) if len(sys.argv) > 1 else 4.0798480084790345
    zb = lambda r: max(0.0, r - rf)
    zt = lambda r: 30.0 - max(0.0, r - rf)
    a, b = rf, 5.0
    section = 30 * (b * b - a * a) / 2 - 2 * ((b ** 3 - a ** 3) / 3 - rf * (b * b - a * a) / 2)
    stock17 = 2 * pi * (30 * rf * rf / 2 + section)
    for spline in (False, True):
        v = volume(spline, zb, zt, stock17, r1, 5.0)
        print("017", "arcs" if spline else "helix", repr(v), "(the file's 1945.354522563)")
