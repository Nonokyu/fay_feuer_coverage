"""Theorem 3 of the article (sup F_U = e^{-(1+z)} for every alpha in (0, 0.10]) with Arb ball arithmetic.

Reduction (SI, proof of Theorem 3):
  D_K(z) := pi_K(z) - e^{-(1+z)} < 0 for every K >= 1 and every z >= z(0.10), where
  pi_K(z) = P{Poisson(g(K)) <= K} = P{Gamma(K + 1) > g(K)} = Q(K + 1, g(K)), g(K) = K + 1 + z sqrt(K + 1).
  Since pi_K(z) e^{1+z} = R_{K+1}(z), R_a(t) = e^{1+t} P{Gamma(a) > a + t sqrt(a)}, and R_a is strictly
  decreasing in t >= 1 for a > 1 (SI, gamma-tail lemma, analytic), it suffices to show D_K(z_lo) < 0 for
  every K >= 1 at the single point z_lo, the lower end of the certified enclosure of z(0.10) (z_lo >= 1).
  K >= K_c (Berry-Esseen): pi_K = P(S_{K+1} > z_lo), S_n the standardized sum of n i.i.d. standard
        exponential variables (K1); pi_K <= 1 - Phi(z_lo) + B/sqrt(K + 1), so D_K(z_lo) < 0 whenever
        B/sqrt(K + 1) < f(z_lo) := e^{-(1+z_lo)} - (1 - Phi(z_lo)).  rho = E|E - 1|^3 = 12/e - 2 (sigma = 1, so
        beta_3 = rho), computed in Arb from the closed form.  Variant (command-line argument):
          ks2012     B = 0.33477 (rho + 0.429)  (Korolev & Shevtsova 2012, Scand. Actuar. J. 2012(2):81-105,
                     Theorem 1, p. 86: i.i.d. summands with zero mean, unit variance, finite beta_3; DEFAULT)
          vanbeek    B = 0.7975 rho  (van Beek 1972, Theorem 6.1; comparison)
  1 <= K < K_c (finite computation): the upper end of the Arb enclosure of pi_K(z_lo) is below the lower end of
        that of e^{-(1+z_lo)} for every K.
The probabilities are Arb enclosures of the regularized upper incomplete gamma function (K1); 1 - Phi from
erfc.  The K loop is split over worker processes (the maximum is order-independent).
Run from the repository root:  .venv/bin/python py/arb_sup.py > output/arb_sup.txt
  (comparison: vanbeek > output/arb_sup_vanbeek.txt)
"""
import sys
import os
import multiprocessing as mp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from arb_lib import *  # noqa: F401,F403

PREC = 64          # precision of the K loop (raised automatically if a sign is not certified)
PREC_SCALAR = 192  # precision of the scalar steps
NPROC = int(os.environ.get("ARB_PROCS", "4"))   # worker processes (the results do not depend on it)


def chunk_max(args):
    """Max over K in [k0, k1) of the exact upper end of the Arb enclosure of pi_K(z) e^{1+z}
    (an upper bound of R_{K+1}(z)); z = num/den exact."""
    num, den, k0, k1, prec = args
    ctx.prec = prec
    z = arb(fmpq(num, den))
    e1z = (1 + z).exp()
    best = None
    bestK = None
    for K in range(k0, k1):
        lam = K + 1 + z * arb(K + 1).sqrt()
        v = Q_reg(K + 1, lam) * e1z
        u = hi(v)
        if best is None or u > best:
            best = u
            bestK = K
    return best, bestK


VARIANTS = {
    "ks2012": ((33477, 100000), (429, 1000), "B = 0.33477 (rho + 0.429) (Korolev & Shevtsova 2012, Theorem 1, i.i.d.)"),
    "vanbeek": ((7975, 10000), (0, 1), "B = 0.7975 rho (van Beek 1972, Theorem 6.1)"),
}


def main():
    variant = sys.argv[1] if len(sys.argv) > 1 else "ks2012"
    c1, c2, vdesc = VARIANTS[variant]
    header("Theorem 3: sup F_U = e^{-(1+z)} for every alpha in (0, 0.10] (Arb); Berry-Esseen variant %s: %s"
           % (variant, vdesc), PREC_SCALAR)
    T = Timer()
    zA = z_enclose(1, 10)
    z_lo = zA[0]
    zs = arb_of(z_lo)
    print("z(0.10) in %s; z_lo = %s (exact dyadic, the lower end); z_lo >= 1: %s"
          % (fmt_iv(arb_interval(*zA), 15), fmt_dn(zs, 15), bool(zs >= 1)))

    print("\n== K >= K_c (Berry-Esseen at z_lo) ==")
    rho = 12 / arb.const_e() - 2                      # E|E - 1|^3 for E ~ Exp(1), sigma = 1
    Bc = arb(fmpq(*c1)) * (rho + arb(fmpq(*c2)))      # Delta_n <= Bc / sqrt(n)
    e_lo = (-(1 + zs)).exp()
    f = e_lo - upper_tail_phi(zs)
    f_lo = arb(f.lower())
    print("f(z_lo) = e^{-(1+z_lo)} - (1 - Phi(z_lo)) in %s; rho = 12/e - 2 in %s; B in %s"
          % (fmt_iv(f, 8), fmt_iv(rho, 8), fmt_iv(Bc, 8)))
    K = int(float(((Bc / f_lo) ** 2).upper())) + 1          # candidate only; verified below
    K = max(K - 50, 2)
    while not (Bc / arb(K + 1).sqrt() < f_lo):
        K += 1
    Kc = K
    bKc = Bc / arb(Kc + 1).sqrt()
    okc = bKc < f_lo
    print("B/sqrt(K + 1) <= %s < f(z_lo) >= %s for all K >= K_c = %d (the bound decreases in K; K_c - 1 fails: %s); margin f(z_lo) - B/sqrt(K_c + 1) >= %s"
          % (fmt_up(bKc, 8), fmt_dn(f_lo, 8), Kc, not (Bc / arb(Kc).sqrt() < f_lo), fmt_dn(f_lo - bKc, 3, True)))
    sys.stdout.flush()

    print("\n== 1 <= K < K_c (finite computation at z_lo; K split over %d processes) ==" % NPROC)
    Ks = list(range(1, Kc))
    nch = 4 * NPROC
    step = (len(Ks) + nch - 1) // nch
    chunks = [(Ks[i], Ks[min(i + step, len(Ks)) - 1] + 1) for i in range(0, len(Ks), step)]
    prec = PREC
    with mp.Pool(NPROC) as pool:
        while True:
            res = pool.map(chunk_max, [(z_lo.numerator, z_lo.denominator, a, b, prec) for (a, b) in chunks])
            r_up = max(r[0] for r in res)
            Kw = [r[1] for r in res if r[0] == r_up][0]
            ctx.prec = PREC_SCALAR
            if arb_of(r_up) < 1:
                break
            prec *= 2
            if prec > 1024:
                raise RuntimeError("not certified")
    ok_fin = arb_of(r_up) < 1
    # the same in the form max_K D_K(z_lo) <= (max ratio - 1) e^{-(1+z_lo)}: an explicit negative bound
    Dmax = hi((arb_of(r_up) - 1) * e_lo)
    print("max_{1<=K<K_c} pi_K(z_lo) e^{1+z_lo} <= %s < 1 (at K = %d); hence max_K D_K(z_lo) <= %s (precision %d bits): %s"
          % (fmt_up(arb_of(r_up), 6), Kw, fmt_up(arb_of(Dmax), 4, True), prec, ok_fin))
    # check (not part of the proof): pi_K by the ratio series in Arb at z_lo for a few K
    ctx.prec = 128
    agree = True
    for K in (1, 2, 3, 10, 100, 1000, Kc):
        lam = K + 1 + zs * arb(K + 1).sqrt()
        if not Q_reg(K + 1, lam).overlaps(pois_le_series(K, lam)):
            agree = False
    print("   check: Q(K + 1, g(K)) and the ratio series in Arb overlap at z_lo for K = 1, 2, 3, 10, 100, 1000, K_c: %s"
          % agree)
    ok = bool(zs >= 1) and okc and ok_fin
    print("\nelapsed %.1f s" % T.s())
    print("PASS" if ok else "FAIL")


if __name__ == "__main__":
    main()
