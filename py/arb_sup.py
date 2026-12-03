"""Theorem 2 of the article (sup F_U = e^{-(1+z)} for alpha in [1e-4, 0.10]) with Arb ball arithmetic.

Same claim and the same reduction as the base-R check of the repository (SI, proof of
Theorem 2):
  D_K(z) := pi_K(z) - e^{-(1+z)} < 0 for every K >= 1 and every z in [z(0.10), z(1e-4)], where
  pi_K(z) = P{Poisson(g(K)) <= K} = Q(K + 1, g(K)), g(K) = K + 1 + z sqrt(K + 1).
  z range: [z_start, z_end] with z_start < z(0.10) and z_end > z(1e-4), certified with erfc.
  K = 1 (analytic): D_1 < 0 iff q(z) = log(3 + sqrt2 z) - 1 - (sqrt2 - 1) z < 0; q is concave, so
        q(z_start) < 0 and q'(z_start) < 0 suffice.
  K >= K_c (Berry-Esseen): pi_K = P(S_{K+1} > z), S_n the standardized sum of n i.i.d. standard
        exponential variables (K1); pi_K <= 1 - Phi(z) + B/sqrt(K + 1), and f(z) = e^{-(1+z)} - (1 - Phi(z))
        is smallest at an end of the range; B/sqrt(K_c + 1) < min f.  rho = E|E - 1|^3 = 12/e - 2
        (sigma = 1, so beta_3 = rho), computed in Arb from the closed form.  Variant (command-line argument):
          ks2012     B = 0.33477 (rho + 0.429)  (Korolev & Shevtsova 2012, Scand. Actuar. J. 2012(2):81-105,
                     Theorem 1, p. 86: i.i.d. summands with zero mean, unit variance, finite beta_3; DEFAULT)
          vanbeek    B = 0.7975 rho  (van Beek 1972, Theorem 6.1; comparison)
  2 <= K <= K_c (finite computation): at grid points z_i (exact dyadic rationals) an upper bound M_i of
        max_K D_K(z_i) is certified negative; since dD_K/dz <= e^{-(1+z)} <= E_i := upper bound of
        e^{-(1+z_i)} for z >= z_i, D_K < 0 on [z_i, z_i + h_i] with h_i <= |M_i|/(2 E_i); z_{i+1} = z_i + h_i.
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


def chunk_max(args):
    """Max over K in [k0, k1) of the exact upper end of the Arb enclosure of pi_K(z); z = num/den."""
    num, den, k0, k1, prec = args
    ctx.prec = prec
    z = arb(fmpq(num, den))
    best = None
    bestK = None
    for K in range(k0, k1):
        lam = K + 1 + z * arb(K + 1).sqrt()
        v = Q_reg(K + 1, lam)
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
    header("Theorem 2: sup F_U = e^{-(1+z)} for alpha in [1e-4, 0.10] (Arb); Berry-Esseen variant %s: %s"
           % (variant, vdesc), PREC_SCALAR)
    T = Timer()
    zA = z_enclose(1, 10)
    zB = z_enclose(1, 10000)
    z_start = zA[0]
    z_end = zB[1]
    print("z(0.10) in %s, z(1e-4) in %s; verified range [z_start, z_end] = %s"
          % (fmt_iv(arb_interval(*zA), 15), fmt_iv(arb_interval(*zB), 15), "[%s, %s]" % (fmt_dn(arb_of(z_start), 15), fmt_up(arb_of(z_end), 15))))

    print("\n== K = 1 (analytic) ==")
    zs = arb_of(z_start)
    s2 = arb(2).sqrt()
    qv = (3 + s2 * zs).log() - 1 - (s2 - 1) * zs
    qd = s2 / (3 + s2 * zs) - (s2 - 1)
    ok1 = (qv < 0) and (qd < 0)
    print("q(z_start) in %s, q'(z_start) in %s: both negative (%s), so D_1 < 0 for all z >= z_start"
          % (fmt_iv(qv, 7), fmt_iv(qd, 7), ok1))

    print("\n== K >= K_c (Berry-Esseen) ==")
    rho = 12 / arb.const_e() - 2                      # E|E - 1|^3 for E ~ Exp(1), sigma = 1
    Bc = arb(fmpq(*c1)) * (rho + arb(fmpq(*c2)))      # Delta_n <= Bc / sqrt(n)

    def f_at(z):
        z = arb_of(z)
        e = (-(1 + z)).exp()
        f = e - upper_tail_phi(z)
        phi = (-(z * z) / 2).exp() / (2 * arb.pi()).sqrt()
        fm = e - phi / z                          # Mills' inequality (K6): 1 - Phi(z) < phi(z)/z
        return f, fm
    fa, fma = f_at(z_start)
    fb, fmb = f_at(z_end)
    fmin = fa if fa.lower() < fb.lower() else fb
    fmin_lo = arb(fmin.lower())
    fm_lo = arb_of(min(lo(fma), lo(fmb)))
    print("f(z_start) in %s, f(z_end) in %s (Mills only: >= %s, >= %s); rho = 12/e - 2 in %s; B in %s"
          % (fmt_iv(fa, 8), fmt_iv(fb, 8), fmt_dn(fma, 7), fmt_dn(fmb, 7), fmt_iv(rho, 8), fmt_iv(Bc, 8)))

    def Kc_of(flo):
        Cr = Bc
        K = int(float(((Cr / flo) ** 2).upper())) + 1          # candidate only; verified below
        K = max(K - 50, 2)
        while not (Cr / arb(K + 1).sqrt() < flo):
            K += 1
        return K
    Kc = Kc_of(fmin_lo)
    Kc_m = Kc_of(fm_lo)
    bKc = Bc / arb(Kc + 1).sqrt()
    okc = bKc < fmin_lo
    print("B/sqrt(K + 1) <= %s < min f >= %s for all K >= K_c = %d (the bound decreases in K; K_c - 1 fails: %s); with Mills' inequality instead of Phi: K_c = %d"
          % (fmt_up(bKc, 8), fmt_dn(fmin_lo, 8), Kc, not (Bc / arb(Kc).sqrt() < fmin_lo), Kc_m))
    sys.stdout.flush()

    print("\n== 2 <= K <= K_c (finite computation on an adaptive z grid; K split over %d processes) ==" % NPROC)
    Ks = list(range(2, Kc + 1))
    nch = 4 * NPROC
    step = (len(Ks) + nch - 1) // nch
    chunks = [(Ks[i], Ks[min(i + step, len(Ks)) - 1] + 1) for i in range(0, len(Ks), step)]
    z = z_start
    npt = 0
    worst = None
    worst_z = None
    worst_K = None
    minabs = None
    grid = []
    with mp.Pool(NPROC) as pool:
        while True:
            prec = PREC
            while True:
                res = pool.map(chunk_max, [(z.numerator, z.denominator, a, b, prec) for (a, b) in chunks])
                pi_up = max(r[0] for r in res)
                Kw = [r[1] for r in res if r[0] == pi_up][0]
                ctx.prec = PREC_SCALAR
                zb = arb_of(z)
                E = (-(1 + zb)).exp()
                M = arb_of(pi_up) - E                     # ball; its upper end is the certified M_i
                if M < 0:
                    break
                prec *= 2
                if prec > 1024:
                    raise RuntimeError("failed at z = %s" % float(z))
            Mu = hi(M)                                    # M_i: exact upper bound of max_K D_K(z_i), < 0
            Eu = hi(E)
            npt += 1
            ratio_u = hi(arb_of(Mu) / arb_of(Eu))         # >= D_K(z_i)/e^{-(1+z_i)}: M_i < 0 and E_i >= e^{-(1+z_i)}
            if worst is None or ratio_u > worst:
                worst, worst_z, worst_K = ratio_u, z, Kw
            if minabs is None or -Mu < minabs:
                minabs = -Mu
            grid.append((float(z), float(Mu), Kw))
            if z >= z_end:
                break
            hb = lo(arb_of(-Mu) / (2 * arb_of(Eu)))       # exact lower bound of |M_i|/(2 E_i)
            g = 2 ** 64
            h = Fraction((hb * g).numerator // (hb * g).denominator, g)   # round down to the grid 2^-64
            assert 0 < h <= hb
            zn = z + h
            z = z_end if zn >= z_end else zn             # the last point is z_end itself (z_end <= z_i + h_i)
            sys.stdout.flush()
    print("grid points: %d (the last at z_end); every point z_i covers [z_i, z_i + h_i] with h_i <= |M_i|/(2 E_i)" % npt)
    for (zz, mm, kk) in grid:
        print("   z_i = %.10f  M_i <= %+.6e  (argmax K = %d)" % (zz, mm, kk))
    print("largest upper bound of max_{2<=K<=K_c} D_K(z_i)/e^{-(1+z_i)}: %s (z = %.5f, K = %d); smallest |M_i| >= %s"
          % (fmt_up(worst, 5), float(worst_z), worst_K, fmt_dn(minabs, 3, True)))
    # check (not part of the proof): pi_K by the ratio series in Arb at the worst point and a few K
    ctx.prec = 128
    zb = arb_of(z_start)
    dmax = arb(0)
    for K in (2, 3, 10, 100, 1000, 10000, Kc):
        lam = K + 1 + zb * arb(K + 1).sqrt()
        a1 = Q_reg(K + 1, lam)
        a2 = pois_le_series(K, lam)
        if not a1.overlaps(a2):
            dmax = arb(1)
    print("   check: Q(K + 1, g(K)) and the ratio series in Arb overlap at z_start for K = 2, 3, 10, 100, 1000, 10000, K_c: %s"
          % (dmax == 0))
    ok = ok1 and okc and z >= z_end
    print("\nelapsed %.1f s" % T.s())
    print("PASS" if ok else "FAIL")


NPROC = int(os.environ.get("ARB_PROCS", "4"))   # worker processes (the results do not depend on it)

if __name__ == "__main__":
    main()
