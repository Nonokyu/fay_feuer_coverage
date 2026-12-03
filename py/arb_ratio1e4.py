"""Proposition S2.1 (the 10^4:1 configuration) with Arb ball arithmetic.

Same claim and the same reduction as the base-R check of the repository (SI, proof of Proposition S2.1):
  Y = r N1 + N2, r = 1e-4, theta1 = 1e6, theta2 = 3.15, alpha = 0.05, mu = 103.15, p = 0.975.
  For fixed n2, a(n) = m^2/s^2 increases and b(n) = s^2/m decreases in n (m = r n + n2 + 1,
  s^2 = r^2 n + n2 + 1; SI, proof of Proposition S2.1), and Gamma(a) is stochastically
  increasing in a (K4), so on a bracket [n_j, n_k]
      P{Gamma(a(n_k)) <= mu/b(n_j)} <= F(n) <= P{Gamma(a(n_j)) <= mu/b(n_k)},  F(n) = P{Gamma(a(n)) <= mu/b(n)},
  and U < mu iff F(n) > p.  The end values are exact rationals; the probabilities are Arb enclosures of
  1 - Q(a, x), and every comparison with p has a certified sign.
  (1) miss for every n1 in [0, 1001600] with N2 = 0 (brackets with margin > 5e-4), and the lower bound
      P(U < mu) >= e^{-3.15} {1 - 1e6/(1e6 + 1600^2)} (Cantelli).
  (2) miss for n1 in [1001601, 1001708]; no miss for n1 in [1001709, 1009025] (N2 = 0) and for n1 in
      W = [990975, 1009025] with 1 <= N2 <= 80; hence
      e^{-3.15} P(N1 <= 1001708) <= P(U < mu) <= the same + P(N1 <= 990974) + P(N1 >= 1009026) + P(N2 >= 81).
  (3) fallback without deciding n1 = 1001708, 1001709.
Differences from the base-R check: probabilities from Arb (regularized incomplete gamma, exp) instead of
series and a rounding-error analysis; the lower Stirling bound omega(a) > 1/(12a + 1) used there is not needed.
Run from the repository root:  .venv/bin/python py/arb_ratio1e4.py > output/arb_ratio1e4.txt
"""
import sys
import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from arb_lib import *  # noqa: F401,F403

PREC = 128
header("Proposition S2.1 (r = 1e-4, theta1 = 1e6, theta2 = 3.15, alpha = 0.05): Arb", PREC)
T = Timer()

r = fmpq(1, 10000)
mu = fmpq(10315, 100)
p = fmpq(975, 1000)
th2 = fmpq(315, 100)
LAM1 = 1000000


def shape_x(n1, n2):
    m = r * n1 + n2 + 1
    s2 = r * r * n1 + n2 + 1
    return m * m / s2, mu * m / s2          # exact rationals a, x = mu/b


def bracket_margin(n, nk, n2, side):
    """Certified enclosure of the bracket margin: side 'miss': P{Gamma(a(nk)) <= x(n)} - p;
    side 'nomiss': p - P{Gamma(a(n)) <= x(nk)}."""
    if side == "miss":
        a = shape_x(nk, n2)[0]
        x = shape_x(n, n2)[1]
        return gamma_cdf(arb(a), arb(x)) - arb(p)
    a = shape_x(n, n2)[0]
    x = shape_x(nk, n2)[1]
    return arb(p) - gamma_cdf(arb(a), arb(x))


def cover(n_from, n_to, n2, side, need=0, h0=1000):
    """Cover the integers n_from..n_to by brackets [n, nk] whose margin is certified > need (same stepping
    as the base-R check). Returns (number of brackets, smallest margin ball)."""
    n = n_from
    h = h0
    nbr = 0
    minm = None
    need_a = arb(need) if not isinstance(need, fmpq) else arb(need)
    while n <= n_to:
        while True:
            nk = min(n + h, n_to)
            mg = bracket_margin(n, nk, n2, side)
            if (mg - need_a) > 0:
                break
            if h == 0:
                raise RuntimeError("bracket failed at n1 = %d, n2 = %d (%s)" % (n, n2, side))
            h = h // 2
        nbr += 1
        if minm is None or mg.lower() < minm.lower():
            minm = mg
        n = nk + 1
        h = max(1, -((-h * 3) // 2))
    return nbr, minm


print("\n== (1) U(n1, 0) < mu for every integer n1 = 0..theta1 + 1600 ==")
c1 = cover(0, 1001600, 0, "miss", need=fmpq(5, 10000))
print("brackets: %d; smallest margin (P(G <= mu) - 0.975 over the brackets) >= %s (brackets chosen with margin > 5e-4)"
      % (c1[0], fmt_dn(c1[1], 4, True)))
e315 = (-arb(th2)).exp()
cant = arb(fmpq(1000000, 1000000 + 1600 * 1600))
lb = e315 * (1 - cant)
ok1 = (lb - arb(fmpq(25, 1000))) > 0
print("P(N2 = 0) = e^-3.15 in %s; Cantelli P(N1 > theta1 + 1600) <= %s" % (fmt_iv(e315, 10), fmt_up(cant, 10)))
print("lower bound of P(U < mu): %s (> 0.025: %s); one-sided coverage <= %s" % (fmt_dn(lb, 10), ok1, fmt_up(1 - lb, 10)))

print("\n== (2) the miss set inside the window, and the enclosure of P(U < mu) ==")
c2 = cover(1001601, 1001708, 0, "miss", need=0, h0=16)
print("N2 = 0, n1 = 1001601..1001708: miss at every n1 (%d brackets, smallest margin >= %s)" % (c2[0], fmt_dn(c2[1], 4, True)))
c3 = cover(1001709, 1009025, 0, "nomiss", need=0, h0=16)
print("N2 = 0, n1 = 1001709..1009025: no miss at any n1 (%d brackets, smallest margin >= %s)" % (c3[0], fmt_dn(c3[1], 4, True)))
nb = 0
mm = None
for n2 in range(1, 81):
    cc = cover(990975, 1009025, n2, "nomiss", need=0, h0=20000)
    nb += cc[0]
    if mm is None or cc[1].lower() < mm.lower():
        mm = cc[1]
print("N2 = 1..80, n1 = 990975..1009025: no miss (%d brackets in total, smallest margin >= %s)" % (nb, fmt_dn(mm, 4, True)))
print("pointwise enclosures of P(G <= mu) - 0.975 near the boundary:")
for n1 in range(1001706, 1001712):
    a, x = shape_x(n1, 0)
    d = gamma_cdf(arb(a), arb(x)) - arb(p)
    print("   n1 = %d: %s" % (n1, fmt_iv(d, 6, True)))
lam1 = arb(LAM1)
main = e315 * pois_le(1001708, lam1)
t_low = pois_le(990974, lam1)
t_high = pois_ge(1009026, lam1)
t_n2 = pois_ge(81, arb(th2))
tails = t_low + t_high + t_n2
P = arb(main.lower()).union(arb((main + tails).upper()))
print("e^-3.15 P(N1 <= 1001708) (Arb ball): %s" % main.str(20, radius=True))
print("tails: P(N1 <= 990974) <= %s, P(N1 >= 1009026) <= %s, P(N2 >= 81) <= %s; total <= %s"
      % (fmt_up(t_low, 3, True), fmt_up(t_high, 3, True), fmt_up(t_n2, 3, True), fmt_up(tails, 3, True)))
print("P(U < mu) in %s; one-sided coverage in %s" % (fmt_iv(P, 13), fmt_iv(1 - P, 13)))
print("one-sided coverage to 10 decimals in %s" % fmt_iv(1 - P, 10))
# check (not part of the proof): the same Poisson probability from the ratio series evaluated in Arb
chk = pois_le_series(1001708, LAM1)
print("   check: P(N1 <= 1001708) from gamma_upper %s; from the ratio series in Arb %s"
      % (pois_le(1001708, lam1).str(15, radius=True), chk.str(15, radius=True)))

print("\n== (3) fallback: the same enclosure without deciding n1 = 1001708 and 1001709 ==")
lo3 = e315 * pois_le(1001707, lam1)
hi3 = e315 * pois_le(1001709, lam1) + tails
P3 = arb(lo3.lower()).union(arb(hi3.upper()))
print("P(U < mu) in %s; one-sided coverage in %s" % (fmt_iv(P3, 10), fmt_iv(1 - P3, 10)))

ok = ok1 and (1 - P).lower() > arb(fmpq(95902485755, 10 ** 11)) and (1 - P).upper() < arb(fmpq(95902485765, 10 ** 11))
print("\nten-decimal statement (one-sided coverage in [0.95902485755, 0.95902485765), i.e. 0.9590248576 to ten decimals): %s" % ok)
print("elapsed %.1f s" % T.s())
print("PASS" if ok else "FAIL")
