"""Shared helpers for the Arb (python-flint) versions of the computer-assisted proofs.

Run the scripts from the repository root, e.g.
    .venv/bin/python py/arb_moderate.py > output/arb_moderate.txt

Conventions
-----------
* Every real quantity is an Arb ball (flint.arb).  Arb guarantees that the ball returned by an operation
  or a special function contains the exact value of the function at every point of the input balls
  (Johansson 2017).  Decimal parameters are entered as exact rationals (flint.fmpq).
* Every decision is taken on a certified sign: `x > 0` for an arb is True only if every point of the ball
  is > 0 (python-flint uses arb_gt).  If a needed sign is not certified, the caller raises the precision
  or refines; no decision is ever taken on a midpoint.
* Probabilities of the gamma and Poisson laws use only the regularized upper incomplete gamma function
  Q(s, x) = Gamma(s, x)/Gamma(s) (arb_hypgeom_gamma_upper with regularized = 1):
      P{Gamma(s) <= x} = 1 - Q(s, x),   P{Poisson(lam) <= K} = Q(K + 1, lam),
      P{Poisson(lam) >= m} = 1 - Q(m, lam)
  (DLMF 8.4.10 / K1 of the SI).  In python-flint 0.9.0 the lower function gamma_lower returns nan for a
  shape given as a ball of positive radius in some regimes (observed); nan is never
  accepted as a decision, but to avoid it the proofs use gamma_upper throughout and use gamma_lower only
  in cross-checks at exact arguments.
* Printed bounds are rounded outwards: lower ends and margins down, upper ends up (fmt_dn, fmt_up, fmt_iv).
"""
import sys
import time
import platform
from fractions import Fraction

import flint
from flint import arb, fmpq, fmpz, ctx


# --------------------------------------------------------------------------------------------------------
# environment
# --------------------------------------------------------------------------------------------------------

def header(title, prec):
    ctx.prec = prec
    print(title)
    print("python-flint %s, FLINT %s, Python %s (%s), %s; working precision %d bits (more where stated)"
          % (flint.__version__, flint.__FLINT_VERSION__, platform.python_version(),
             platform.python_implementation(), platform.machine(), prec))
    sys.stdout.flush()


class Timer:
    def __init__(self):
        self.t0 = time.time()

    def s(self):
        return time.time() - self.t0


# --------------------------------------------------------------------------------------------------------
# exact conversions and outward-rounded printing
# --------------------------------------------------------------------------------------------------------

def exact_fraction(x):
    """Exact value of an exact arb (e.g. x.lower(), x.upper(), x.mid()) as a Fraction."""
    m, e = x.mid().man_exp()
    m = int(m)
    e = int(e)
    return Fraction(m * 2 ** e) if e >= 0 else Fraction(m, 2 ** (-e))


def lo(x):
    """Exact lower end of the ball x as a Fraction."""
    return exact_fraction(x.lower())


def hi(x):
    """Exact upper end of the ball x as a Fraction."""
    return exact_fraction(x.upper())


def _fmt_fraction(q, digits, sci, up):
    """Decimal string of q rounded down (up=False) or up (up=True) at `digits` decimals (fixed) or
    `digits` significant digits after the point (sci)."""
    if q == 0:
        return ("%." + str(digits) + ("e" if sci else "f")) % 0.0
    if sci:
        neg = q < 0
        a = -q if neg else q
        e = 0
        while a >= 10:
            a /= 10
            e += 1
        while a < 1:
            a *= 10
            e -= 1
        # a in [1, 10); round a (or -a) in the requested direction
        scale = 10 ** digits
        val = a * scale if not neg else -a * scale
        n = (val.numerator // val.denominator) if not up else -((-val.numerator) // val.denominator)
        if abs(n) >= 10 * scale:     # carried to the next decade
            n = n // 10 if n > 0 else -((-n) // 10)
            e += 1
        s = "-" if n < 0 else ""
        n = abs(n)
        ds = str(n)
        return "%s%s.%se%+03d" % (s, ds[0], ds[1:], e)
    scale = 10 ** digits
    val = q * scale
    n = (val.numerator // val.denominator) if not up else -((-val.numerator) // val.denominator)
    s = "-" if n < 0 else ""
    n = abs(n)
    ip, fp = divmod(n, scale)
    return "%s%d.%0*d" % (s, ip, digits, fp)


def fmt_dn(x, digits, sci=False):
    q = lo(x) if isinstance(x, arb) else Fraction(x)
    return _fmt_fraction(q, digits, sci, up=False)


def fmt_up(x, digits, sci=False):
    q = hi(x) if isinstance(x, arb) else Fraction(x)
    return _fmt_fraction(q, digits, sci, up=True)


def fmt_iv(x, digits, sci=False):
    return "[%s, %s]" % (fmt_dn(x, digits, sci), fmt_up(x, digits, sci))


def q(num, den=1):
    """Exact rational num/den as an arb ball (exact if dyadic, otherwise a tight enclosure)."""
    return arb(fmpq(num, den))


def float_down(x):
    """A double that is <= every point of the ball x (certified)."""
    f = float(x.lower())
    while not (arb(f) <= x.lower()):
        import math
        f = math.nextafter(f, -float("inf"))
    return f


def float_up(x):
    f = float(x.upper())
    while not (arb(f) >= x.upper()):
        import math
        f = math.nextafter(f, float("inf"))
    return f


def certify(fn, prec_list=(64, 128, 256, 512, 1024)):
    """Evaluate fn() at increasing precision until it returns a non-None result; fn must return None when
    a needed sign is not certified at the current precision."""
    old = ctx.prec
    try:
        for p in prec_list:
            ctx.prec = p
            r = fn()
            if r is not None:
                return r
    finally:
        ctx.prec = old
    raise RuntimeError("not certified up to %d bits" % prec_list[-1])


# --------------------------------------------------------------------------------------------------------
# probabilities
# --------------------------------------------------------------------------------------------------------

def finite(x):
    return x.is_finite() and not x.is_nan()


def Q_reg(s, x):
    """Regularized upper incomplete gamma Q(s, x) (arb_hypgeom_gamma_upper, regularized = 1). s, x arb."""
    r = arb(x).gamma_upper(arb(s), regularized=1)
    if not finite(r):
        raise ArithmeticError("gamma_upper not finite at s = %s, x = %s" % (s, x))
    return r


def _meet(b1, b2, what):
    """Intersection of two rigorous enclosures of the same number (must overlap)."""
    if not b1.overlaps(b2):
        raise ArithmeticError("enclosures of %s do not overlap: %s, %s" % (what, b1, b2))
    return b1.intersection(b2)


def gamma_cdf(a, x):
    """P{Gamma(a) <= x} = 1 - Q(a, x).  If a and x are exact, the regularized lower function P(a, x)
    (arb_hypgeom_gamma_lower) is also computed and, when finite, intersected with 1 - Q (both are
    rigorous enclosures; this only narrows the ball when 1 - Q suffers cancellation)."""
    r = 1 - Q_reg(a, x)
    a = arb(a)
    x = arb(x)
    if a.is_exact() and x.is_exact():
        r2 = x.gamma_lower(a, regularized=1)
        if finite(r2):
            r = _meet(r, r2, "P(%s, %s)" % (a, x))
    return r


def pois_le(K, lam):
    """P{Poisson(lam) <= K} = Q(K + 1, lam) for an integer K >= 0."""
    return Q_reg(K + 1, lam)


def pois_ge(m, lam):
    """P{Poisson(lam) >= m} = P{Gamma(m) <= lam} for an integer m >= 1 (= 1 for m <= 0)."""
    if m <= 0:
        return arb(1)
    lam = arb(lam)
    r = gamma_cdf(arb(m), lam)
    if not lam.is_exact():
        # P{Poisson(lam) >= m} increases in lam (its derivative is p(m - 1; lam) > 0, K1), so the values
        # at the exact ends of the ball bound it over the ball
        r2 = gamma_cdf(arb(m), lam.lower()).lower().union(gamma_cdf(arb(m), lam.upper()).upper())
        r = _meet(r, arb(r2), "P(Poisson >= %d)" % m)
    return r


def pois_le_series(K, lam, rel=1e-40):
    """CHECK ONLY (not used in the proofs): P{Poisson(lam) <= K} for lam > K from the ratio series
    p(K) sum_j prod_{i<j} (K - i)/lam with the geometric remainder bound (as in the base-R check)."""
    lam = arb(lam)
    t = arb(1)
    s = arb(1)
    j = 0
    while True:
        if K - j <= 0:
            return pois_pmf(K, lam) * s
        t = t * (K - j) / lam
        s += t
        j += 1
        if t < rel:
            qr = arb(K - j) / lam              # ratio of the next term; ratios decrease in j
            rem = t * qr / (1 - qr)
            return pois_pmf(K, lam) * (s + arb(0).union(rem))


def pois_pmf(n, lam):
    """p(n; lam) = exp(-lam + n log lam - lgamma(n + 1))."""
    lam = arb(lam)
    if n == 0:
        return (-lam).exp()
    return (-lam + n * lam.log() - arb(n + 1).lgamma()).exp()


# --------------------------------------------------------------------------------------------------------
# the normal quantile z = Phi^{-1}(1 - alpha/2)
# --------------------------------------------------------------------------------------------------------

SQRT2 = None


def upper_tail_phi(x):
    """1 - Phi(x) = erfc(x / sqrt 2) / 2 (arb_hypgeom_erfc)."""
    x = arb(x)
    return (x / arb(2).sqrt()).erfc() / 2


def z_enclose(alpha_num, alpha_den, width_bits=100, prec=192):
    """Exact dyadic rationals zl < zh (Fractions) with 1 - Phi(zl) > alpha/2 > 1 - Phi(zh), certified
    with erfc.  Since 1 - Phi is strictly decreasing, z = Phi^{-1}(1 - alpha/2) lies in (zl, zh).
    The candidate comes from erfcinv; only the two erfc evaluations are used in the proof."""
    old = ctx.prec
    ctx.prec = prec
    try:
        alpha = q(alpha_num, alpha_den)
        half = q(alpha_num, 2 * alpha_den)
        cand = arb.erfcinv(alpha) * arb(2).sqrt()       # candidate only
        c = exact_fraction(cand.mid())
        eps = Fraction(1, 2 ** width_bits)
        while True:
            zl = c - eps
            zh = c + eps
            # round the ends to dyadics with few bits (exact)
            zl = Fraction(int((zl * 2 ** (width_bits + 8)).__floor__()), 2 ** (width_bits + 8))
            zh = Fraction(-int((-zh * 2 ** (width_bits + 8)).__floor__()), 2 ** (width_bits + 8))
            tl = upper_tail_phi(arb(fmpq(zl.numerator, zl.denominator))) - half
            th = upper_tail_phi(arb(fmpq(zh.numerator, zh.denominator))) - half
            if tl > 0 and th < 0:
                return zl, zh
            eps *= 4
            if eps > Fraction(1, 1000):
                raise RuntimeError("z enclosure failed")
    finally:
        ctx.prec = old


def arb_of(fr):
    """Fraction -> arb (exact for dyadic fractions at sufficient precision)."""
    return arb(fmpq(fr.numerator, fr.denominator))


def arb_interval(lo_fr, hi_fr):
    """A ball containing the interval [lo_fr, hi_fr] (Fractions)."""
    return arb_of(lo_fr).union(arb_of(hi_fr))


# --------------------------------------------------------------------------------------------------------
# Berry-Esseen bounds for i.i.d. summands: Delta_n <= be_coef(variant, beta3) / sqrt(n)
# --------------------------------------------------------------------------------------------------------

BE_VARIANTS = {
    # Korolev & Shevtsova (2012), Scand. Actuar. J. 2012(2):81-105, Theorem 1 (p. 86): for i.i.d. summands
    # with mean 0, variance 1 and beta_3 = E|X|^3 < infinity, sup_x |P(S_n < x sqrt n) - Phi(x)|
    # <= 0.33477 (beta_3 + 0.429)/sqrt(n).  Default.
    "ks2012": "0.33477 (beta3 + 0.429)  [Korolev & Shevtsova 2012, Theorem 1]",
    # van Beek (1972), Theorem 6.1: C beta_3 / sqrt(n) with C = 0.7975 (comparison).
    "vanbeek": "0.7975 beta3  [van Beek 1972, Theorem 6.1]",
}


def be_coef(variant, beta3):
    """Coefficient B with Delta_n <= B/sqrt(n), for an upper bound beta3 (arb) of the standardized third
    absolute moment; both forms are increasing in beta3."""
    beta3 = arb(beta3)
    if variant == "ks2012":
        return arb(fmpq(33477, 100000)) * (beta3 + arb(fmpq(429, 1000)))
    if variant == "vanbeek":
        return arb(fmpq(7975, 10000)) * beta3
    raise ValueError(variant)
