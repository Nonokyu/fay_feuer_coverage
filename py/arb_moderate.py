"""Proposition 2 of the article (moderate two-weight counterexample) with Arb ball arithmetic.

Same claim and the same reduction as the base-R check of the repository (SI, Appendix S2):
  Y = r N1 + N2, r = 1/100, theta1 = 300 (c = 3), N1 ~ Poisson(theta1), N2 ~ Poisson(theta2) independent.
  U = p-quantile of the gamma law with mean y + 1 and variance v + 1 (y = r n1 + n2, v = r^2 n1 + n2),
  p = 1 - alpha/2, mu = r theta1 + theta2.
  (a) alpha = 0.05, theta2 = 3.45 (mu = 6.45): P(U < mu) > 0.025.
  (b) alpha = 0.01, theta2 = 4.35 (mu = 7.35): P(U < mu) > 0.01 = alpha (so the two-sided coverage of the 99%
      interval is below 0.99 by Lemma S1.1).
Reduction: every lattice point of the window n1 in [150, 500], n2 in [0, 40] is decided separately. At
(n1, n2) the gamma law is b Gamma(a), a = (y + 1)^2/(v + 1), b = (v + 1)/(y + 1), and U < mu iff
P{Gamma(a) <= x} > p with x = mu/b = mu (y + 1)/(v + 1) (continuous, strictly increasing distribution
function).  a and x are exact rationals; P{Gamma(a) <= x} = 1 - Q(a, x) is enclosed by Arb and its
difference from p must have a certified sign (else the precision is raised).
P(U < mu) = S_in + P(miss, outside the window), with S_in = sum over the window's miss points of
p(n1; theta1) p(n2; theta2) (an Arb ball, every point decided) and
0 <= P(miss, outside) <= P(N1 <= 149) + P(N1 >= 501) + P(N2 >= 41).
Differences from the base-R check: the Poisson probabilities and tails come from Arb (exp/lgamma and the
regularized incomplete gamma) instead of Stirling bounds, series and a rounding-error analysis; the
monotonicity of p(n; lambda) in lambda is not needed because theta2 is exact.
Run from the repository root:  .venv/bin/python py/arb_moderate.py > output/arb_moderate.txt
"""
import sys
import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from arb_lib import *  # noqa: F401,F403

PREC = 128
header("Proposition 2 (r = 1/100, theta1 = 300): Arb enclosures of P(U < mu)", PREC)
T = Timer()

r = fmpq(1, 100)
TH1 = 300
N1W = range(150, 501)
N2W = range(0, 41)
print("window n1 = %d..%d, n2 = %d..%d (%d lattice points)" % (N1W[0], N1W[-1], N2W[0], N2W[-1], len(N1W) * len(N2W)))


def decide(a, x, p):
    """Return (+1, margin) if P{Gamma(a) <= x} > p (miss), (-1, margin) if < p, certified."""
    def f():
        d = gamma_cdf(arb(a), arb(x)) - arb(p)
        if d > 0:
            return (1, d)
        if d < 0:
            return (-1, -d)
        return None
    return certify(f, (PREC, 256, 512, 1024))


def run_claim(label, a_num, a_den, th2, thr):
    t0 = Timer()
    p = 1 - fmpq(a_num, 2 * a_den)
    mu = r * TH1 + th2
    print("\n== (%s) alpha = %s, theta2 = %s, mu = %s, p = %s ==" % (label, fmpq(a_num, a_den), th2, mu, p))
    miss = []
    nmiss = nnon = 0
    min_margin = None
    min_margin_miss = None
    chk_bad = 0
    for n2 in N2W:
        for n1 in N1W:
            Y1 = r * n1 + n2 + 1
            V1 = r * r * n1 + n2 + 1
            a = Y1 * Y1 / V1
            x = mu * Y1 / V1
            s, m = decide(a, x, p)
            if min_margin is None or m < min_margin:
                min_margin = m
            if s > 0:
                miss.append((n1, n2))
                nmiss += 1
                if min_margin_miss is None or m < min_margin_miss:
                    min_margin_miss = m
            else:
                nnon += 1
    # Poisson probabilities
    th1 = arb(TH1)
    th2a = arb(th2)
    p1 = {n1: pois_pmf(n1, th1) for n1 in N1W}
    p2 = {n2: pois_pmf(n2, th2a) for n2 in N2W}
    S_in = arb(0)
    for (n1, n2) in miss:
        S_in += p1[n1] * p2[n2]
    t1lo = pois_le(N1W[0] - 1, th1)
    t1hi = pois_ge(N1W[-1] + 1, th1)
    t2hi = pois_ge(N2W[-1] + 1, th2a)
    tails = t1lo + t1hi + t2hi
    P_lo = S_in.lower()
    P_hi = (S_in + tails).upper()
    P = arb(P_lo).union(arb(P_hi))
    ok = (S_in - arb(thr)) > 0
    print("points: %d verified U < mu, %d verified U >= mu, 0 undecided; smallest margin |P(G <= mu) - p| >= %s (U < mu: >= %s)"
          % (nmiss, nnon, fmt_dn(min_margin, 4, True), fmt_dn(min_margin_miss, 4, True)))
    print("outside the window: P(N1 <= %d) <= %s, P(N1 >= %d) <= %s, P(N2 >= %d) <= %s"
          % (N1W[0] - 1, fmt_up(t1lo, 3, True), N1W[-1] + 1, fmt_up(t1hi, 3, True), N2W[-1] + 1, fmt_up(t2hi, 3, True)))
    print("sum over the miss points in the window (Arb ball): %s, radius %s" % (S_in.str(20, radius=True), fmt_up(S_in.rad(), 2, True)))
    print("P(U < mu) in %s; one-sided coverage of the upper limit in %s" % (fmt_iv(P, 13), fmt_iv(1 - P, 13)))
    print("P(U < mu) to 10 decimals: in %s" % fmt_iv(P, 10))
    print("lower bound of P(U < mu) - %s >= %s" % (thr, fmt_dn(S_in - arb(thr), 4, True)))
    # check (not part of the proof): gamma_lower at exact dyadic corners of the enclosures of a and x
    # (P{Gamma(a) <= x} decreases in a, increases in x), compared with the decisions above
    nchk = 0
    for n2 in (0, 1, 2, 5, 10, 40):
        for n1 in (150, 250, 300, 330, 400, 500):
            Y1 = r * n1 + n2 + 1
            V1 = r * r * n1 + n2 + 1
            ab = arb(Y1 * Y1 / V1)
            xb = arb(mu * Y1 / V1)
            lo_c = xb.lower().gamma_lower(ab.upper(), regularized=1)
            hi_c = xb.upper().gamma_lower(ab.lower(), regularized=1)
            P1 = gamma_cdf(ab, xb)
            if not (finite(lo_c) and finite(hi_c) and lo_c.lower() <= P1.upper() and P1.lower() <= hi_c.upper()):
                chk_bad += 1
            nchk += 1
    print("   check: 1 - gamma_upper agrees with gamma_lower at exact corners at %d of %d sample points" % (nchk - chk_bad, nchk))
    print("RESULT (%s): %s (%.1f s)" % (label, "verified" if ok and nmiss + nnon == len(N1W) * len(N2W) else "NOT verified", t0.s()))
    return ok


ok_a = run_claim("a", 5, 100, fmpq(345, 100), fmpq(25, 1000))
ok_b = run_claim("b", 1, 100, fmpq(435, 100), fmpq(1, 100))
print("\nelapsed %.1f s" % T.s())
print("PASS" if (ok_a and ok_b) else "FAIL")
