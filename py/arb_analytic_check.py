"""Proposition 1 (analytic counterexample): Arb check of the numerical facts of the hand proof, with the
Berry-Esseen bound of Korolev & Shevtsova (2012, Theorem 1).

The proof itself (SI, Appendix S1) is analytic; this script only confirms
the hand-checkable inequalities that a reader would verify.
Setting: r = 1e-12, theta1 = 1e16, theta2 = 2.98, alpha = 0.05, p = 0.975, c = 1e4, mu = 10002.98.
On A = {|X - c| <= 0.005} with N2 = 0 the upper gamma law is Gamma(a) scaled, sqrt(a) > 1e4, and
P(G <= mu) = P{Gamma(a) <= a + x sqrt(a)} with x > 1.974.
Lemma S1.2 (a): Gamma(a) is the sum of n = ceil(a) i.i.d. Gamma(beta), beta = a/n in (1/2, 1]; the
standardized summand has mean 0, variance 1 and beta_3 <= (3 + 6/beta)^{1/2} < sqrt(15) (Cauchy-Schwarz,
mu_2 = beta, mu_4 = 3 beta^2 + 6 beta).  Korolev & Shevtsova (2012, Theorem 1):
    sup_x |P{Gamma(a) <= a + x sqrt a} - Phi(x)| <= 0.33477 (beta_3 + 0.429)/sqrt(n)
                                               <= 0.33477 (sqrt(15) + 0.429)/sqrt(a)
(the gamma law is continuous, so the left-continuous convention of the theorem does not matter; n >= a).
Hand chain:
    P(G <= mu) >= Phi(1.974) - 0.33477 (sqrt(15) + 0.429)/1e4
               >= Phi(1.96) + 0.014 phi(2) - 0.33477 x 4.302/1e4
               >  0.975 + 0.000754 - 0.000145 > 0.975,
with sqrt(15) < 3.873 (3.873^2 = 15.000129), so sqrt(15) + 0.429 < 4.302, and 0.33477 x 4.302 = 1.44018054 < 1.45.
Run from the repository root:  .venv/bin/python py/arb_analytic_check.py > output/arb_analytic_check.txt
"""
import sys
import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from arb_lib import *  # noqa: F401,F403

header("Proposition 1: Arb check of the hand-checkable numerical facts (Berry-Esseen: Korolev & Shevtsova 2012)", 128)
Q_ = lambda n, d=1: arb(fmpq(n, d))
Phi = lambda x: 1 - upper_tail_phi(x)
phi = lambda x: (-(arb(x) ** 2) / 2).exp() / (2 * arb.pi()).sqrt()
checks = []


def chk(label, cond, detail=""):
    checks.append(cond)
    print("%-72s %s %s" % (label, "OK" if cond else "FAILED", detail))


s15 = arb(15).sqrt()
chk("sqrt(15) < 3.873  (3.873^2 = 15.000129)", s15 < Q_(3873, 1000), fmt_iv(s15, 8))
chk("3.873^2 = 15.000129 exactly (rational arithmetic)", fmpq(3873, 1000) ** 2 == fmpq(15000129, 1000000))
chk("sqrt(15) + 0.429 < 4.302", s15 + Q_(429, 1000) < Q_(4302, 1000))
prod = Q_(33477, 100000) * Q_(4302, 1000)
chk("0.33477 x 4.302 = 1.44018054 exactly (rational arithmetic)", fmpq(33477, 100000) * fmpq(4302, 1000) == fmpq(144018054, 10 ** 8))
term_hand = prod / 10 ** 4
chk("0.33477 x 4.302 / 1e4 < 0.000145", term_hand < Q_(145, 10 ** 6))
term = Q_(33477, 100000) * (s15 + Q_(429, 1000)) / 10 ** 4
print("   Berry-Esseen term 0.33477 (sqrt(15) + 0.429)/1e4 in %s" % fmt_iv(term, 4, True))
chk("Phi(1.96) > 0.975", Phi(Q_(196, 100)) > Q_(975, 1000), fmt_iv(Phi(Q_(196, 100)), 9))
chk("e < 2.7183", arb.const_e() < Q_(27183, 10000))
chk("e^2 < 2.7183^2 < 7.39", Q_(27183, 10000) ** 2 < Q_(739, 100))
chk("pi < 3.1416 and 2 pi < 6.2832 < 2.5067^2", (arb.pi() < Q_(31416, 10000)) and (Q_(62832, 10000) < Q_(25067, 10000) ** 2))
chk("phi(2) > 1/(7.39 x 2.5067) > 0.0539", (phi(2) > 1 / (Q_(739, 100) * Q_(25067, 10000))) and (1 / (Q_(739, 100) * Q_(25067, 10000)) > Q_(539, 10000)), fmt_iv(phi(2), 6))
chk("0.014 x 0.0539 > 0.000754  (= 0.0007546)", Q_(14, 1000) * Q_(539, 10000) > Q_(754, 10 ** 6))
chk("0.975 + 0.000754 - 0.000145 > 0.975", Q_(975, 1000) + Q_(754, 10 ** 6) - Q_(145, 10 ** 6) > Q_(975, 1000))
direct = Phi(Q_(1974, 1000)) - term
chk("direct: Phi(1.974) - 0.33477 (sqrt(15) + 0.429)/1e4 > 0.975", direct > Q_(975, 1000),
    "margin " + fmt_iv(direct - Q_(975, 1000), 4, True))
# the rest of the proof (no Berry-Esseen term)
chk("1.975/(1 + 1e-8) > 1.974", Q_(1975, 1000) / (1 + Q_(1, 10 ** 8)) > Q_(1974, 1000))
chk("Chebyshev: 1 - 1e-8/0.005^2 = 0.9996 (rational arithmetic)", 1 - fmpq(1, 10 ** 8) / fmpq(5, 1000) ** 2 == fmpq(9996, 10000))
chk("e^0.02 >= 1.02 and e^3 < 2.7183^3 < 20.086", (Q_(2, 100).exp() >= Q_(102, 100)) and (Q_(27183, 10000) ** 3 < Q_(20086, 1000)))
chk("0.9996 x 1.02/20.086 > 0.9996 x 0.05078 > 0.0507",
    (Q_(102, 100) / Q_(20086, 1000) > Q_(5078, 10 ** 5)) and (Q_(9996, 10000) * Q_(5078, 10 ** 5) > Q_(507, 10 ** 4)))
pe = Q_(9996, 10000) * (-Q_(298, 100)).exp()
chk("direct: 0.9996 e^{-2.98} > 0.0507", pe > Q_(507, 10 ** 4), fmt_iv(pe, 6))
print("\nPASS" if all(checks) else "\nFAIL")
