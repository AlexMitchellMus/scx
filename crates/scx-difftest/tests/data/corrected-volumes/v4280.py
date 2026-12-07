# Truth for t_booleans.rs `CORRECTED`: 4280-circular-pattern-of-sweep-cut-groove-on-hub, from
# the method in its case file: the groove is the r 2 tube about the hub's profile arc (flat
# ends square to the arc), its volume inside the hub the integral of (1 - rho cos(psi) / R)
# rho over the tube's coordinates.  The psi integral is exact between the crossings of the
# hub's surface; s (arc angle) and rho are adaptive Gauss-Legendre.  `python3 v4280.py [tol]`
# (tol 1e-7 gave 162.45243660261733; tol 1e-9, nine minutes, 162.45243660242912).
# No solidcore, no scx.
from math import pi, sqrt, atan2, cos, sin
import sys
from gl import gl, gl_nodes

OX, OZ = 38.75, 37.5
R = sqrt((30-OX)**2 + (5-OZ)**2)
assert abs(R - sqrt((18-OX)**2+(11-OZ)**2)) < 1e-12 and abs(R - sqrt((10-OX)**2+(20-OZ)**2)) < 1e-12
def X(z):
    return 30.0 if z <= 5.0 else OX - sqrt(R*R - (z-OZ)**2)

# hub
V_hub = pi*(30**2*5 + gl(lambda z: X(z)**2, 5, 20, 24, 4))
th1 = atan2(5-OZ, 30-OX); th2 = atan2(20-OZ, 10-OX)
L = R*abs(th1-th2)
print("R", R, "L", L, "V_hub", repr(V_hub))

def depth(theta, rho, psi):
    w = R - rho*cos(psi)
    x = OX + w*cos(theta); z = OZ + w*sin(theta); y = rho*sin(psi)
    return min(20.0 - z, X(z) - sqrt(x*x + y*y))

def inner(theta, rho):
    """The integral over psi in (-pi, pi) of (1 - rho cos psi / R) where the point is in the hub."""
    n = 192
    ps = [pi*i/n for i in range(n+1)]
    ds = [depth(theta, rho, p) for p in ps]
    F = lambda p: p - rho/R*sin(p)
    tot = 0.0
    start = 0.0 if ds[0] > 0 else None
    for i in range(n):
        a, b = ds[i], ds[i+1]
        if (a > 0) != (b > 0):
            lo, hi = ps[i], ps[i+1]
            for _ in range(60):
                m = 0.5*(lo+hi)
                if (depth(theta, rho, m) > 0) == (a > 0): lo = m
                else: hi = m
            r = 0.5*(lo+hi)
            if a > 0:
                tot += F(r) - F(start); start = None
            else:
                start = r
    if start is not None:
        tot += F(pi) - F(start)
    return 2*tot

nodes8 = gl_nodes(8); nodes16 = gl_nodes(16)
def quad(f, a, b, tol, depth_=0):
    def rule(nodes, lo, hi):
        xs, ws = nodes; m = 0.5*(lo+hi); r = 0.5*(hi-lo)
        return r*sum(w*f(m+r*x) for x, w in zip(xs, ws))
    c = rule(nodes8, a, b); d = rule(nodes16, a, b)
    if (abs(c-d) <= tol and depth_ >= 3) or depth_ >= 40:
        return d
    m = 0.5*(a+b)
    return quad(f, a, m, tol/2, depth_+1) + quad(f, m, b, tol/2, depth_+1)

def groove(tol):
    def at_theta(theta):
        return quad(lambda rho: rho*inner(theta, rho), 0.0, 2.0, tol/20)
    lo, hi = min(th1, th2), max(th1, th2)
    return R*quad(at_theta, lo, hi, tol)

for tol in [float(a) for a in sys.argv[1:]] or [1e-7]:
    g = groove(tol)
    print(tol, repr(g), repr(V_hub - 6*g)); sys.stdout.flush()
