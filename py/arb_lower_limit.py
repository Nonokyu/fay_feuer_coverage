"""Lower Garwood limit versus n - z sqrt(n):  P{Gamma(n) <= n - z sqrt(n)} < alpha/2 for every integer n >= 1.

Equivalently l(n) = Q_{alpha/2}(n, n) > n - z sqrt(n) (the alpha/2 quantile of Gamma(n, 1)).
The argument is the proof of Lemma S1.8 of the Supporting Information (Section S1.7; computations in
Section S2.2).  This script certifies the computational parts:

  Part 1  every alpha in {0.10, 0.05, 0.01, 0.001}, every integer n with z^2 < n <= N0:
          P{Gamma(n) <= n - z sqrt n} < alpha/2 with Arb (regularized upper incomplete gamma).
          For alpha = 0.05, 0.01, 0.001 this is only a cross-check of the analytic Theorem (z^2 >= 3);
          for alpha = 0.10 it is the finite part of the proof.
  Part 2  alpha = 0.10, n > N0: the explicit bound of the proof of Lemma S1.8 (case n > 10^4),
          Delta(n) <= tau * [A + tau*Q2 + tau^2*C] with tau = n^{-1/2} <= tau0 = N0^{-1/2};
          the bracket is increasing in tau, so it suffices that A + tau0*Q2 + tau0^2*C < 0.
  Part 3  (analytic lemma, sanity only) the series identity behind the Theorem:
          (3 - s^2) L(s) - 3 s - 3 s^2 / 2 > 0 on a grid of s in (0, 1) (not needed for the proof).

Run from the repository root:
    .venv/bin/python py/arb_lower_limit.py > output/arb_lower_limit.txt
"""
import sys
import os
from fractions import Fraction

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from arb_lib import header, Timer, q, z_enclose, arb_of, Q_reg, upper_tail_phi, fmt_dn, fmt_up  # noqa: E402
from flint import arb, ctx  # noqa: E402

PREC = 128
N0 = 10000         # Part 1 covers n <= N0; Part 2 covers n > N0 (alpha = 0.10)
U1 = 4             # split point of Part 2
LEVELS = [(1, 10), (1, 20), (1, 100), (1, 1000)]


def phi(x):
    return (-(x * x) / 2).exp() / (2 * arb.pi()).sqrt()


def part1(an, ad, zl, zh):
    """max over z^2 < n <= N0 of P{Gamma(n) <= n - zl sqrt n} - alpha/2 (certified < 0)."""
    half = q(an, 2 * ad)
    z_lo = arb_of(zl)
    nmin = int((zh * zh).__floor__()) + 1           # n > zh^2 >= z^2 guarantees n - z sqrt n > 0
    # for n <= floor(zh^2) the point n - z sqrt n is <= 0 unless zl^2 < n <= zh^2 (not the case here)
    assert int((zl * zl).__floor__()) == int((zh * zh).__floor__())
    worst = None
    worst_n = None
    ratio_max = None
    for n in range(nmin, N0 + 1):
        x_hi = n - z_lo * arb(n).sqrt()              # >= n - z sqrt n since z > zl; P increasing in x
        P = 1 - Q_reg(arb(n), x_hi)
        d = P - half
        if not (d < 0):
            raise RuntimeError("Part 1 not certified at alpha = %d/%d, n = %d: %s" % (an, ad, n, d))
        if worst is None or d.upper() > worst.upper():
            worst, worst_n = d, n
        r = P / half
        if ratio_max is None or r.upper() > ratio_max.upper():
            ratio_max = r
    return nmin, worst, worst_n, ratio_max


def moments(z, U, kmax):
    """m_k = int_z^U u^k phi(u) du, k = 0..kmax (closed-form recursion, Arb)."""
    m = [None] * (kmax + 1)
    m[0] = upper_tail_phi(z) - upper_tail_phi(U)
    m[1] = phi(z) - phi(U)
    for k in range(2, kmax + 1):
        m[k] = z ** (k - 1) * phi(z) - U ** (k - 1) * phi(U) + (k - 1) * m[k - 2]
    return m


def poly_mul(p, r):
    out = [arb(0)] * (len(p) + len(r) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(r):
            out[i + j] = out[i + j] + a * b
    return out


def part2(zl, zh):
    """alpha = 0.10, n > N0.  Returns (A, Q2, C, bracket at tau0)."""
    z = arb_of(zl).union(arb_of(zh))      # every quantity below is evaluated on the whole z-ball
    U = arb(U1)
    tau0 = 1 / arb(N0).sqrt()
    s0 = U * tau0
    assert s0 < 1
    m = moments(z, U, 12)
    # A = int_z^U (u - u^3/3) phi = -phi(z)(z^2-1)/3 + phi(U)(U^2-1)/3 (also from the moments)
    A = m[1] - m[3] / 3
    A_closed = -phi(z) * (z * z - 1) / 3 + phi(U) * (U * U - 1) / 3
    assert A.overlaps(A_closed)
    # C = int_z^U u^3 / (3 (1 - s0)) phi
    C = m[3] / (3 * (1 - s0))
    # P(u) = u + u^3/3 + tau0 (u^2/2 + u^4/4) + tau0^2 u^3 / (3 (1 - s0)) >= |a| + tau |b| + tau^2 c
    P = [arb(0), arb(1), tau0 / 2, arb(1) / 3 + tau0 * tau0 / (3 * (1 - s0)), tau0 / 4]
    P2 = poly_mul(P, P)
    intP2 = sum((P2[k] * m[k] for k in range(len(P2))), arb(0))
    Pmax = sum((P[k] * U ** k for k in range(len(P))), arb(0))     # P increasing on [z, U]
    Q2 = (tau0 * Pmax).exp() * intP2 / 2
    bracket = A + tau0 * Q2 + tau0 * tau0 * C
    # b(u) = u^2/2 - u^4/4 <= 0 on [z, U] because z^2 > 2
    assert (z * z - 2) > 0
    return A, Q2, C, bracket, tau0


def part3():
    """Sanity: (3 - s^2) L(s) - 3s - 3s^2/2 > 0 on a grid (the proof uses the series, not this grid)."""
    worst = None
    for i in range(1, 1000):
        s = q(i, 1000)
        L = -((1 - s).log())
        d = (3 - s * s) * L - 3 * s - 3 * s * s / 2
        if not (d > 0):
            raise RuntimeError("series identity check failed at s = %s" % s)
        r = d / s ** 4
        if worst is None or r.lower() < worst.lower():
            worst = r
    return worst


def main():
    header("Lower Garwood limit vs n - z sqrt n (py/arb_lower_limit.py); N0 = %d, U1 = %d" % (N0, U1), PREC)
    T = Timer()
    zs = {}
    for an, ad in LEVELS:
        zl, zh = z_enclose(an, ad)
        zs[(an, ad)] = (zl, zh)
        print("alpha = %d/%d: z in (%s, %s); z^2 in (%s, %s); z^2 >= 3: %s"
              % (an, ad, fmt_dn(arb_of(zl), 16), fmt_up(arb_of(zh), 16),
                 fmt_dn(arb_of(zl) ** 2, 10), fmt_up(arb_of(zh) ** 2, 10), bool(arb_of(zl) ** 2 >= 3)))
    print()
    print("Part 1: P{Gamma(n) <= n - z sqrt n} - alpha/2 < 0 for z^2 < n <= N0 (Arb, certified)")
    for an, ad in LEVELS:
        zl, zh = zs[(an, ad)]
        nmin, worst, worst_n, ratio = part1(an, ad, zl, zh)
        print("  alpha = %d/%d: n = %d..%d all certified; max of (P - alpha/2) <= %s at n = %d; "
              "max P/(alpha/2) <= %s" % (an, ad, nmin, N0, fmt_up(worst, 6, sci=True), worst_n,
                                        fmt_up(ratio, 8)))
        sys.stdout.flush()
    print("  (n <= z^2: n - z sqrt n <= 0, probability 0)")
    print()
    print("Part 2: alpha = 0.10, n > N0 = %d (analytic bound, constants in Arb)" % N0)
    zl, zh = zs[(1, 10)]
    A, Q2, C, bracket, tau0 = part2(zl, zh)
    print("  A  = int_z^U1 (u - u^3/3) phi(u) du in [%s, %s]" % (fmt_dn(A, 10), fmt_up(A, 10)))
    print("  Q2 = exp(tau0 * max P) * int P^2 phi / 2 <= %s" % fmt_up(Q2, 8))
    print("  C  = int u^3 phi / (3 (1 - s0)) <= %s" % fmt_up(C, 8))
    print("  A + tau0 Q2 + tau0^2 C <= %s  (tau0 = N0^{-1/2})" % fmt_up(bracket, 8))
    if not (bracket < 0):
        raise RuntimeError("Part 2 not certified")
    print()
    print("Part 3 (sanity only): min over s = i/1000 of [(3 - s^2) L(s) - 3s - 3s^2/2] / s^4 >= %s "
          "(series: coefficient of s^4 is 1/4)" % fmt_dn(part3(), 6))
    print()
    print("elapsed %.1f s" % T.s())
    print("PASS")


if __name__ == "__main__":
    main()
