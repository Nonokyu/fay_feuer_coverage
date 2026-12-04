"""Theorem S2 (fixed-c limit) via Proposition S1.10 with Arb ball arithmetic.

Reduction (SI, proof of Proposition S1.10):
  For alpha = 0.05: W(a) := P{Gamma(a) > a + t sqrt(a)} < alpha/2 for every a > 1, where t = u0 - 1,
  u0 = log(2/alpha) = log 40; equivalently R_a(t) = e^{1+t} W(a) < 1.  Every alpha < 0.05 then follows
  analytically: t increases as alpha decreases, t(0.05) >= 1 (certified below), and R_a is strictly decreasing
  in t >= 1 for a > 1 (SI, gamma-tail lemma).
  (i)   1 < a <= a_1 = 1 + eps_1 (analytic): Lambda <= eps D + eps^2 E, so eps_1 E + D < 0 suffices
        (D = log u0 + gamma - 1 - t/2 + 1/u0, E = t/8 + (1 + t/2)/u0; Euler's gamma from Arb).
  (ii)  a_1 <= a <= A (finite computation): brackets [a_i, a_{i+1}] covering [a_1, A]; by K4 and since
        a + t sqrt(a) increases, W(a) <= Q(a_{i+1}, a_i + t sqrt(a_i)) on the bracket; the Arb enclosure of
        the right side must be certified < alpha/2.
  (iii) a >= A (analytic, Lemma S1.2 (a)): W(a) <= 1 - Phi(t) + B15/sqrt(a) < alpha/2, where Gamma(a) is the
        sum of n = ceil(a) i.i.d. Gamma(beta), beta = a/n in (1/2, 1], whose standardized third absolute moment
        is at most (3 + 6/beta)^{1/2} <= sqrt(15) (Cauchy-Schwarz), and n >= a.  Berry-Esseen variant
        (command-line argument): ks2012 (default) B15 = 0.33477 (sqrt(15) + 0.429) [Korolev & Shevtsova 2012,
        Theorem 1]; vanbeek B15 = 0.7975 sqrt(15) [van Beek 1972] (comparison).  With
        1 - Phi(t) = erfc(t/sqrt 2)/2 from Arb.
The bracket ends a_i are doubles (exact dyadic rationals).
Run from the repository root:  .venv/bin/python py/arb_fixed_c.py > output/arb_fixed_c.txt
  (comparison: vanbeek > output/arb_fixed_c_vanbeek.txt)
"""
import sys
import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from arb_lib import *  # noqa: F401,F403

PREC = 128
VARIANT = sys.argv[1] if len(sys.argv) > 1 else "ks2012"
header("Theorem S2 / Proposition S1.10: psi_p(a) < psi_p(1) for a > 1, alpha = 0.05 (Arb; alpha < 0.05 by the gamma-tail lemma); Berry-Esseen %s: %s"
       % (VARIANT, BE_VARIANTS[VARIANT]), PREC)
T = Timer()
B15 = be_coef(VARIANT, arb(15).sqrt())      # Delta <= B15/sqrt(a) for Gamma(a), a >= 1
print("B15 in %s" % fmt_iv(B15, 8))
all_ok = True

for (an, ad) in ((5, 100),):
    t0 = Timer()
    half = arb(fmpq(an, 2 * ad))
    two_a = fmpq(2 * ad, an)
    u0 = arb(two_a).log()
    t = u0 - 1
    ok_t = t >= 1
    print("\n== alpha = %s: u0 = log(%s) in %s, t in %s; t >= 1: %s ==" % (fmpq(an, ad), two_a, fmt_iv(u0, 12), fmt_iv(t, 12), ok_t))
    # (i)
    D = u0.log() + arb.const_euler() - 1 - t / 2 + 1 / u0
    E = t / 8 + (1 + t / 2) / u0
    a1 = 1.0 + min(0.9 * (-float(D.mid()) / float(E.mid())), 1.0)   # candidate double; verified below
    eps1 = a1 - 1.0                                                  # exact (Sterbenz)
    eps1_a = arb(eps1)                                               # exact
    assert arb(a1) - 1 == eps1_a                                     # a_1 - 1 = eps_1 exactly
    chk_i = eps1_a * E + D
    ok_i = (chk_i < 0) and (eps1_a > 0) and (eps1_a <= 1)
    print("(i)   D in %s, E in %s; eps_1 >= %s, a_1 >= %s (exact doubles, printed rounded down); eps_1 E + D <= %s < 0: %s"
          % (fmt_iv(D, 6), fmt_iv(E, 6), fmt_dn(eps1_a, 6), fmt_dn(arb(a1), 6), fmt_up(chk_i, 6), ok_i))
    # (iii)
    tail = upper_tail_phi(t)
    rem = half - tail
    assert rem > 0
    A = 1.01 * float(((B15 / rem) ** 2).upper())   # candidate; verified below
    while True:
        rhs = tail + B15 / arb(A).sqrt()
        if rhs < half:
            break
        A *= 1.001
    ok_iii = rhs < half
    print("(iii) 1 - Phi(t) in %s; for a >= A = %s: 1 - Phi(t) + B15/sqrt(a) <= %s < alpha/2: %s"
          % (fmt_iv(tail, 6, True), fmt_up(arb(A), 5, True), fmt_up(rhs, 7), ok_iii))
    # (ii)
    a = a1
    h = 1e-3
    nst = 0
    min_gap = None
    n_cmp = n_agree = n_skip = 0
    while a < A:
        while True:
            an_ = a + h
            x = arb(a) + t * arb(a).sqrt()
            Qb = Q_reg(arb(an_), x)
            gap = (half - Qb) / half
            if gap > 0:
                break
            h = h / 2
            if h < 1e-12:
                raise RuntimeError("bracket failed at a = %r" % a)
        if min_gap is None or gap.lower() < min_gap.lower():
            min_gap = gap
        if nst % 97 == 0:    # check (not part of the proof): gamma_lower at the exact ends of the ball x
            Pl = x.lower().gamma_lower(arb(an_), regularized=1)
            Pu = x.upper().gamma_lower(arb(an_), regularized=1)
            if finite(Pl) and finite(Pu) and Pl.rad() < 1e-20 and Pu.rad() < 1e-20:
                n_cmp += 1
                # 1 - Pu <= Q(a', x) <= 1 - Pl for every x in the ball: the Arb ball of Q must meet [1 - Pu, 1 - Pl]
                if (1 - Pu).lower() <= Qb.upper() and Qb.lower() <= (1 - Pl).upper():
                    n_agree += 1
            else:
                n_skip += 1
        a = an_
        nst += 1
        h = h * 1.5
    ok_ii = min_gap > 0
    print("(ii)  %d brackets on [a_1, a_end], a_end = %s >= A; smallest relative gap (alpha/2 - upper bound)/(alpha/2) >= %s"
          % (nst, fmt_dn(arb(a), 4, True), fmt_dn(min_gap, 4, True)))
    print("      check: every 97th bracket, 1 - gamma_lower at the exact ends of x brackets gamma_upper at %d of %d points (%d skipped: gamma_lower ball wider than 1e-20)"
          % (n_agree, n_cmp, n_skip))
    ok = ok_t and ok_i and ok_ii and ok_iii and a >= A
    all_ok = all_ok and ok
    print("RESULT alpha = %s: %s (%.1f s)" % (fmpq(an, ad), "verified" if ok else "NOT verified", t0.s()))

print("\nelapsed %.1f s" % T.s())
print("PASS" if all_ok else "FAIL")
