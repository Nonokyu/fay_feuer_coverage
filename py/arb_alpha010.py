"""Limiting two-sided coverage at alpha = 0.10 over the breakpoints up to theta2 = 24,000, in ball arithmetic.

Main text, Section 4.4 (numerical statement, not a theorem): at
alpha = 0.10 no limiting two-sided coverage below 0.90 was found for theta2 <= 24,000.  The double-precision
computation is R/02a_limit_two_weight.R (function two_sided_endpoints; output line "0.1 ... 0.900001
(23939.1472; ...)").  This script repeats it with Arb, independently of R:
  * z = Phi^{-1}(0.95) is enclosed by certified erfc evaluations (arb_lib.z_enclose); g(n) = n + 1 + z sqrt(n + 1)
    (n = 0..30000) and h(n) = n - z sqrt(n) (n >= ceil(z^2/4), h > 0) are balls over that enclosure.
  * One-sided limits as in R/02a: the right limit at every g(n) < 24,000 and the left limit at every
    h(n) < 24,000; at a right limit at g(K0): K = K0 and m = the first n with h(n) > g(K0); at a left limit at
    h(m0): m = m0 and K = the last n with g(n) < h(m0).  Every comparison between breakpoints that fixes K or
    m is certified on the balls (an n below ceil(z^2/4) has h(n) <= 0 and never counts).
  * The limiting two-sided coverage there is 1 - P_theta(N <= K) - P_theta(N >= m) at theta = the breakpoint,
    enclosed with the regularized upper incomplete gamma function (K1).
Printed: the number of one-sided limits, the number whose coverage is certified below 0.90 (expected 0), the
smallest coverage with its location, and its excess over 0.90.
Run from the repository root:  .venv/bin/python py/arb_alpha010.py > output/arb_alpha010.txt
"""
import sys
import os
import math
import bisect
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from arb_lib import *  # noqa: F401,F403

PREC = 128
header("Limiting two-sided coverage at alpha = 0.10, one-sided limits at the breakpoints up to theta2 = 24,000 (Arb)", PREC)
T = Timer()
NMAX = 30000
THETA_MAX = 24000

zl, zh = z_enclose(1, 10)
z = arb_interval(zl, zh)
print("z = Phi^{-1}(0.95) in %s" % fmt_iv(z, 15))
g = [n + 1 + z * arb(n + 1).sqrt() for n in range(NMAX + 1)]
n0 = int(math.ceil(float(zh) ** 2 / 4))
assert all(arb(n) <= z * z for n in range(0, n0))          # h(n) <= 0 for n < n0: sqrt(n) <= z
hn = list(range(n0, NMAX + 1))
h = {n: n - z * arb(n).sqrt() for n in hn}
hpos = [n for n in hn if h[n] > 0]
assert hpos == list(range(hpos[0], NMAX + 1)) and all(not (h[n] > 0) for n in range(n0, hpos[0]))
gmid = [float(b.mid()) for b in g]
hmid = [float(h[n].mid()) for n in hpos]


def first_h_above(t, strict):
    """The first n with h(n) > t (strict) or h(n) >= t (not strict, t = h(m0) itself), certified."""
    j = bisect.bisect_right(hmid, float(t.mid())) if strict else bisect.bisect_left(hmid, float(t.mid()))
    m = hpos[j]
    if strict:
        assert h[m] > t and (m - 1 < hpos[0] or h[m - 1] < t)
    else:
        assert m - 1 < hpos[0] or h[m - 1] < t
    return m


def last_g_below(t):
    """The last n with g(n) < t (-1 if none), certified."""
    j = bisect.bisect_left(gmid, float(t.mid())) - 1
    assert (j < 0 or g[j] < t) and g[j + 1] > t
    return j


items = []
for K0 in range(NMAX + 1):
    if not (g[K0] < THETA_MAX):
        break
    items.append((g[K0], K0, first_h_above(g[K0], True), "right limit at g(%d)" % K0))
for m0 in hpos:
    if not (h[m0] < THETA_MAX):
        break
    items.append((h[m0], last_g_below(h[m0]), m0, "left limit at h(%d)" % m0))
print("one-sided limits: %d (%d at g(n), %d at h(n)); classification certified for all"
      % (len(items), sum(1 for it in items if it[3].startswith("right")), sum(1 for it in items if it[3].startswith("left"))))

nine = arb(fmpq(9, 10))
below = 0
best = None
for (t, K, m, lab) in items:
    pu = Q_reg(K + 1, t) if K >= 0 else arb(0)
    pl = 1 - Q_reg(m, t)
    cov = 1 - pu - pl
    if cov < nine:
        below += 1
    if best is None or cov.lower() < best[0].lower():
        best = (cov, t, K, m, lab)
cov, t, K, m, lab = best
print("one-sided limits with coverage certified below 0.90: %d" % below)
print("smallest coverage: %s at theta2 in %s (%s; K = %d, m = %d); excess over 0.90 in %s"
      % (fmt_iv(cov, 12), fmt_iv(t, 6), lab, K, m, fmt_iv(cov - nine, 4, True)))
print("   compare R/02a (double precision): 0.900001 at theta2 = 23939.1472")
ok = below == 0 and (cov - nine) > 0
print("\nelapsed %.1f s" % T.s())
print("PASS" if ok else "FAIL")
