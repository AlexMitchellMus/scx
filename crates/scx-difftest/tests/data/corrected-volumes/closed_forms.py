# Truths for t_booleans.rs `CORRECTED`: 2243-step-export-flanged-enclosure and
# 4877-pocket-on-tab-joined-to-chamfered-disc, from the methods in their case files at full
# precision.  Run `python3 closed_forms.py`.
from math import pi, sqrt, asin
from gl import gl

# 2243: the flange and the body, less the cavity, plus the gusset and two standoffs.
body = 80 * 79 - (4 - pi) * 9          # the rounded rectangle 0..80 x 0..79, corners r 3
flange = 100 * 79 - (4 - pi) * 9       # -10..90 x 0..79, 2.5 thick, holding the body's footprint
v2243 = flange * 2.5 + body * 30 - 74 * 73 * 30 + 8 * 8 * 30 + 2 * pi * 2.5 ** 2 * 3
print("2243", repr(v2243))

# 4877: the disc r 25, 10 high, less its 1 mm bottom chamfer ring (Pappus), plus the tab
# x 0..20, y -34..-22, z 0..4, less the tab inside the disc, less the pocket 10 x 4 x 0.6
# (wholly in the tab outside the disc).  At height z the disc's radius is R = 24 + z below
# z = 1 and 25 above; the tab's rectangle inside it is the circular segment
# int_22^R sqrt(R^2 - y^2) dy = R^2 pi / 4 - 11 sqrt(R^2 - 484) - R^2 asin(22 / R) / 2.
def inside(R):
    return R * R * pi / 4 - 11 * sqrt(R * R - 484) - R * R / 2 * asin(22 / R)

overlap = gl(lambda z: inside(24 + z), 0, 1, 24, 4) + 3 * inside(25)
disc = pi * 25 ** 2 * 10 - pi * (25 - 1 / 3)
v4877 = disc + 20 * 12 * 4 - overlap - 24
print("4877", repr(v4877))
