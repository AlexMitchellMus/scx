# Written for solidcorex. Apache-2.0.
"""Reference vectors for scx_num::fmath::{sind, cosd} (research 79, DX7).

Independent of the Rust code and of any libm: the argument is reduced exactly in rational
arithmetic (Fraction), pi comes from Machin's formula, and sin and cos are summed from their
series in 200-digit decimal arithmetic, so each value is within 1e-190 of the true one;
float() then rounds it once, to nearest. No true value lies within 1e-190 of a halfway
point (sin(pi q) is rational only at 0, +-1/2 and +-1 for rational q, all doubles).

Usage: python3 degrees_reference.py > degrees_vectors.txt
Each line: x, sind(x), cosd(x) as the hexadecimal bits of the doubles.
"""
import random
import struct
from decimal import Decimal, getcontext
from fractions import Fraction

getcontext().prec = 200


def arctan_inv(n):
    x = Decimal(1) / n
    s = t = x
    k = 1
    n2 = n * n
    while True:
        t = -t / n2
        k += 2
        d = t / k
        if abs(d) < Decimal(10) ** -198:
            return s
        s += d


PI = 4 * (4 * arctan_inv(5) - arctan_inv(239))
C = PI / 180  # pi / 180


def dec(fr):
    return Decimal(fr.numerator) / Decimal(fr.denominator)


def sin_cos_series(y):
    y2 = y * y
    s, term, k = y, y, 1
    while abs(term) > Decimal(10) ** -199 * (abs(s) if s else 1):
        term = -term * y2 / ((2 * k) * (2 * k + 1))
        s += term
        k += 1
        if term == 0:
            break
    c, term, k = Decimal(1), Decimal(1), 1
    while True:
        term = -term * y2 / ((2 * k - 1) * (2 * k))
        c += term
        k += 1
        if abs(term) < Decimal(10) ** -199:
            break
    return s, c


def sind_cosd(x):
    """Correctly rounded (sind, cosd) of the double x. Zeros: cosd's is +0; sind is odd, so
    sind(-x) = -sind(x), -0 for a negative x and for x = -0."""
    if x == 0:
        return x, 1.0
    neg = x < 0
    s, c = _sind_cosd_pos(abs(x))
    if c == 0:
        c = 0.0
    return (-s if neg else s), c


def _sind_cosd_pos(x):
    t = Fraction(x) % 360
    n = round(t / 90)
    r = t - 90 * n
    n %= 4
    if r == 0:
        s, c = Decimal(0), Decimal(1)
    else:
        s, c = sin_cos_series(dec(r) * C)
    # sin(90 n + r), cos(90 n + r)
    sin = [s, c, -s, -c][n]
    cos = [c, -s, -c, s][n]
    sin, cos = float(sin), float(cos)
    return (0.0 if sin == 0 else sin), (0.0 if cos == 0 else cos)


def bits(x):
    return struct.unpack(">Q", struct.pack(">d", x))[0]


def next_after(x, k):
    b = bits(x)
    for _ in range(abs(k)):
        b += 1 if (k > 0) == (x >= 0) else -1
    return struct.unpack(">d", struct.pack(">Q", b))[0]


def main():
    rng = random.Random(0x5EED_D7)
    xs = []
    # every multiple of 30 degrees around zero, and 15 degrees (sqrt terms)
    xs += [30.0 * k for k in range(-48, 49)]
    xs += [15.0 * k for k in range(-48, 49)]
    # multiples of 90 of every size a double can hold: 90 * 2^j, odd multiples of 360
    xs += [90.0 * 2.0 ** j for j in range(0, 960, 7)]
    xs += [-90.0 * 2.0 ** j for j in range(3, 960, 31)]
    for _ in range(60):
        m = rng.randrange(1, 1 << 46)
        xs.append(90.0 * m)
        xs.append(-90.0 * m)
    # near multiples of 90, a few ulps either side, at several scales
    for _ in range(300):
        k = rng.randrange(-(1 << rng.randrange(1, 44)), 1 << rng.randrange(1, 44))
        xs.append(next_after(90.0 * k, rng.randrange(-6, 7)))
    # uniform on a turn and a half
    xs += [rng.uniform(-540, 540) for _ in range(500)]
    # log-uniform magnitudes from subnormals to near overflow
    for _ in range(500):
        e = rng.uniform(-330, 307.5)
        xs.append(rng.choice([-1, 1]) * 10.0 ** e)
    # integers up to 2^70, and random bit patterns (finite)
    xs += [float(rng.randrange(-(1 << 70), 1 << 70)) for _ in range(150)]
    for _ in range(150):
        b = rng.getrandbits(64)
        x = struct.unpack(">d", struct.pack(">Q", b))[0]
        if x == x and abs(x) != float("inf"):
            xs.append(x)
    xs += [0.0, -0.0, 5e-324, -5e-324, 1e-310, 2.2250738585072014e-308, 1.7976931348623157e308,
           -1.7976931348623157e308, 0.5, 45.0, 1.0, 89.99999999999999, 90.00000000000001]
    seen = set()
    for x in xs:
        if bits(x) in seen:
            continue
        seen.add(bits(x))
        s, c = sind_cosd(x)
        print(f"{bits(x):016x} {bits(s):016x} {bits(c):016x}")


if __name__ == "__main__":
    main()
