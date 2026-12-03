"""Theorem S1 (infimum of the limiting two-sided coverage, alpha = 0.05, 0.01, 0.001) with Arb.

Same claim and the same reduction as the base-R check of the repository (SI, proof of Theorem S1, Steps 1-4):
  sup_{theta > 0} {F_U(theta) + F_L(theta)} = T(z) := e^{-(1+z)} + P(Poisson(1+z) >= m*), approached as
  theta decreases to 1 + z; F_U(theta) = P_theta(N <= K(theta)), K(theta) = #{n : g(n) < theta} - 1,
  g(n) = n + 1 + z sqrt(n + 1); F_L(theta) = P_theta(N >= m(theta)), m(theta) = min{n : h(n) > theta},
  h(n) = n - z sqrt(n); m* = m(1 + z).
Step 1: z lies in (zl, zh) (certified with erfc).  g_lo(n) is a double <= the Arb lower end of
  n + 1 + zl sqrt(n + 1) <= g(n), and h_hi(n) a double >= the Arb upper end of n - zl sqrt(n) >= h(n)
  (n > zl^2/4, n >= 1; for the other n, h(n) <= 0 and they are never in {n : h(n) > theta}, theta > 0).
  B(theta) = P_theta(N <= K_hi) + P_theta(N >= m_lo) >= F_U + F_L.
Step 2: between consecutive breakpoints (doubles, compared exactly) (K_hi, m_lo) is constant with
  m_lo >= K_hi + 2 (checked through h_hi(n) <= n and g_lo(n) > n + 1 for every n), so the supremum is a
  one-sided limit: the right limit at every g_lo point, the left limit at every h_hi point (both at a common
  point), and the left limit at the first breakpoint beyond Theta.
Step 3: the first peak (m(1+z) = m*, K = 0 on (1+z, b2), G decreasing via b2^{m*-1}/(m*-1)! < 1, and the
  bound v0 on (h_prev, 1+z] with m0 = m*).
Step 4: every other one-sided limit, and the bound of Lemma S1.7 (Berry-Esseen through Lemma S1.2 (a):
  Poisson(theta) as the sum of n = ceil(theta) i.i.d. Poisson(beta), beta in (1/2, 1], standardized third absolute
  moment <= (3 + 1/beta)^{1/2} <= sqrt(5); term 2 B5/sqrt(Theta), B5 = 0.33477 (sqrt(5) + 0.429) for ks2012
  (default, Korolev & Shevtsova 2012, Theorem 1) or 0.7975 sqrt(5) for vanbeek (comparison))
  for theta >= Theta, is below T_lo, the lower end of the Arb enclosure of T(z) over z in [zl, zh].
Probabilities: Arb enclosures of the regularized upper incomplete gamma Q (K1); Phi from erfc.
The evaluation of the one-sided limits is split over worker processes (the maximum is order-independent).
Run from the repository root:  .venv/bin/python py/arb_twosided.py > output/arb_twosided.txt
  (comparison: vanbeek > output/arb_twosided_vanbeek.txt)
"""
import sys
import os
import math
import bisect
import multiprocessing as mp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from arb_lib import *  # noqa: F401,F403

PREC = 64
PREC_SCALAR = 192
NPROC = int(os.environ.get("ARB_PROCS", "4"))   # worker processes (the results do not depend on it)
VARIANT = sys.argv[1] if len(sys.argv) > 1 else "ks2012"


def eval_chunk(args):
    """Max over the chunk of the exact upper end of the Arb enclosure of B at (t, K, m)."""
    items, prec = args
    ctx.prec = prec
    best = None
    bi = None
    for (i, t, K, m) in items:
        tb = arb(t)                                     # t is a double: exact
        B = 1 - Q_reg(m, tb)                            # P_t(N >= m), m >= 1
        if K >= 0:
            B = B + Q_reg(K + 1, tb)                    # P_t(N <= K)
        u = hi(B)
        if best is None or u > best:
            best, bi = u, i
    return best, bi


def run_level(an, ad, Theta, pool):
    t0 = Timer()
    ctx.prec = PREC_SCALAR
    zl_f, zh_f = z_enclose(an, ad)
    zl = arb_of(zl_f)
    zh = arb_of(zh_f)
    zball = arb_interval(zl_f, zh_f)
    print("\n== alpha = %s, Theta = %d ==" % (fmpq(an, ad), Theta))
    Nmax = int(math.ceil(Theta + 12 * math.sqrt(Theta) + 60))
    # breakpoints as doubles (certified directions)
    ctx.prec = 128
    g_lo = [float_down(n + 1 + zl * arb(n + 1).sqrt()) for n in range(Nmax + 1)]
    zl2_4 = zl * zl / 4
    hn = [n for n in range(1, Nmax + 1) if arb(n) > zl2_4]
    assert all(not (arb(n) > zl2_4) for n in range(1, hn[0])) and hn == list(range(hn[0], Nmax + 1))
    # n in [1, hn[0]) have n <= zl^2/4 (certified as "not >" only at the boundary; see the check below)
    for n in range(1, hn[0]):
        assert arb(n) <= zl2_4 or arb(n).sqrt() <= zl    # h(n) <= 0 for these n: n <= z^2 (sqrt(n) <= zl <= z)
    h_hi = [float_up(n - zl * arb(n).sqrt()) for n in hn]
    h_lo = [float_down(n - zh * arb(n).sqrt()) for n in hn]
    assert all(h_hi[i + 1] > h_hi[i] for i in range(len(h_hi) - 1))          # increasing (exact on doubles)
    assert all(h_hi[i] <= hn[i] for i in range(len(hn)))                       # h_hi(n) <= n
    assert all(g_lo[n] > n + 1 for n in range(Nmax + 1))                       # g_lo(n) > n + 1
    hidx = {n: i for i, n in enumerate(hn)}
    one_zl = float_down(1 + zl)
    one_zh = float_up(1 + zh)
    # m* (Step 3)
    i1 = next(i for i in range(len(hn)) if h_hi[i] > one_zh)
    m1 = hn[i1]
    ok_m = ((h_hi[hidx[m1 - 1]] < one_zl) if (m1 - 1) in hidx else True) and (h_lo[i1] > one_zh)
    # breakpoints up to Theta and the first beyond
    gB = [x for x in g_lo if x <= Theta]
    hB = [x for x in h_hi if 0 < x <= Theta]
    nxt = min(next(x for x in g_lo if x > Theta), next(x for x in h_hi if x > Theta))
    bp = sorted(set(gB) | set(hB))
    gS = set(gB)
    hS = set(hB)
    b2 = next(x for x in bp if x > g_lo[0])
    top_ok = ok_m and g_lo[1] >= b2 and b2 > one_zh
    m0 = hn[next(i for i in range(len(hn)) if h_hi[i] > g_lo[0])]
    ctx.prec = PREC_SCALAR
    v0 = pois_ge(m0, 1 + zh)                    # P_theta(N >= m0) increases in theta; theta <= 1 + z <= 1 + zh
    dec = arb(b2) ** (m1 - 1) / arb(m1).gamma()      # b2^{m*-1}/(m*-1)!
    # one-sided limits (Step 2): right limits at g_lo points except g_lo(0); left limits at h_hi points, at
    # g_lo(0) and at the first breakpoint beyond Theta
    tr = [x for x in bp if x in gS and x > g_lo[0]]
    tl = [x for x in bp if x in hS] + [g_lo[0], nxt]
    items = []
    k = 0
    for t in tr:
        K = bisect.bisect_right(g_lo, t) - 1           # #{g_lo <= t} - 1
        j = bisect.bisect_right(h_hi, t)               # first h_hi > t
        items.append((k, t, K, hn[j]))
        k += 1
    for t in tl:
        K = bisect.bisect_left(g_lo, t) - 1            # #{g_lo < t} - 1
        j = bisect.bisect_left(h_hi, t)                # first h_hi >= t
        items.append((k, t, K, hn[j]))
        k += 1
    assert all(m >= K + 2 for (_, _, K, m) in items)
    # T(z) over the enclosure of z
    T = (-(1 + zball)).exp() + pois_ge(m1, 1 + zball)
    T_lo = arb(T.lower())
    # evaluate B at all one-sided limits
    nch = 16 * NPROC
    step = (len(items) + nch - 1) // nch
    prec = PREC
    while True:
        res = pool.map(eval_chunk, [(items[i:i + step], prec) for i in range(0, len(items), step)])
        Bmax = max(r[0] for r in res)
        imax = [r[1] for r in res if r[0] == Bmax][0]
        ctx.prec = PREC_SCALAR
        if (T_lo - arb_of(Bmax)) > 0 or prec >= 512:
            break
        prec *= 2
    _, tw, Kw, mw = items[imax]
    # Lemma S1.7 for theta >= Theta, evaluated over the enclosure of z
    ctx.prec = PREC_SCALAR
    sT = arb(Theta).sqrt()

    def large_theta_bound(Th, variant):
        sT = arb(Th).sqrt()
        B5 = be_coef(variant, arb(5).sqrt())
        b0 = zball * zball / 2 - 1 + zball * (1 + zball) / sT
        assert b0 > 0
        x1 = -zball + b0 / sT                         # Phi(x1) = 1 - Phi(-x1)
        x2 = zball - 1 / sT
        return upper_tail_phi(-x1) + upper_tail_phi(x2) + 2 * B5 / sT
    tb = large_theta_bound(Theta, VARIANT)
    # information only: the smallest integer Theta' >= max(1 + z, 1) at which the bound is below T_lo
    # (the bound decreases in Theta); the proof uses Theta as above
    lo_T, hi_T = 5, Theta                              # 5 > 1 + z for the three levels
    if (T_lo - large_theta_bound(hi_T, VARIANT)) > 0:
        while hi_T - lo_T > 1:
            mid = (lo_T + hi_T) // 2
            if (T_lo - large_theta_bound(mid, VARIANT)) > 0:
                hi_T = mid
            else:
                lo_T = mid
        theta_min = hi_T
    else:
        theta_min = None
    ok = (top_ok and dec < 1 and m0 == m1 and (T_lo - arb_of(Bmax)) > 0 and (T_lo - tb) > 0
          and (T_lo - v0) > 0)
    print("z in %s; m* = %d (the same for every z in the enclosure: %s); top piece (1 + z, b2), b2 >= %.6f: K = 0 and decreasing (b2^{m*-1}/(m*-1)! <= %s < 1): %s"
          % (fmt_iv(zball, 15), m1, ok_m, b2, fmt_up(dec, 4), top_ok and dec < 1))
    print("T(z) = e^{-(1+z)} + P(Poisson(1+z) >= m*) in %s; infimum of the two-sided coverage 1 - T in %s"
          % (fmt_iv(T, 12), fmt_iv(1 - T, 12)))
    print("1 - T to seven decimals: %s" % fmt_iv(1 - T, 7))
    print("one-sided limits evaluated: %d (breakpoints <= Theta: %d g_lo, %d h_hi); largest upper bound %s at theta = %.4f (K = %d, m = %d); T_lo - largest >= %s"
          % (len(items), len(gB), len(hB), fmt_up(arb_of(Bmax), 7), tw, Kw, mw, fmt_dn(T_lo - arb_of(Bmax), 4, True)))
    print("large-theta bound (Lemma S1.7, %s) for theta >= Theta: %s; T_lo - bound >= %s"
          % (VARIANT, fmt_up(tb, 7), fmt_dn(T_lo - tb, 4, True)))
    print("   information only: the smallest Theta for which this bound is below T_lo: %s" % theta_min)
    print("theta in (h_prev, 1 + z]: F_U + F_L <= P(Poisson(1 + zh) >= m0 = %d) <= %s (m0 = m*: %s)"
          % (m0, fmt_up(v0, 3, True), m0 == m1))
    print("RESULT alpha = %s: %s (precision of the limits %d bits; %.1f s)"
          % (fmpq(an, ad), "verified" if ok else "NOT verified", prec, t0.s()))
    sys.stdout.flush()
    return ok


def main():
    header("Theorem S1: infimum of the limiting two-sided coverage (Arb), Berry-Esseen %s: %s; one-sided limits split over %d processes"
           % (VARIANT, BE_VARIANTS[VARIANT], NPROC), PREC_SCALAR)
    T = Timer()
    oks = []
    with mp.Pool(NPROC) as pool:
        oks.append(run_level(1, 100, 40369, pool))
        oks.append(run_level(1, 1000, 80125, pool))
        oks.append(run_level(5, 100, 484931, pool))
    print("\nelapsed %.1f s" % T.s())
    print("PASS" if all(oks) else "FAIL")


if __name__ == "__main__":
    main()
