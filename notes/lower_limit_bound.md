# The bound for large n in Lemma S1.8 (α = 0.10)

This note gives the complete derivation of the bound used for $\alpha=0.10$ and $n>10^4$ in the proof of Lemma S1.8 of the Supporting Information (Section S1.7). The Supporting Information states the form of the bound and the enclosed constants; this note derives every step, so that the bound can be checked by hand, with the constants recomputed by `py/arb_lower_limit.py` (output `output/arb_lower_limit.txt`, Part 2).

## 1. Notation and starting point

$\mathrm{Gam}(n)$ is the gamma distribution with shape $n$ and scale 1, $\phi$ and $\Phi$ are the standard normal density and distribution function, $z=\Phi^{-1}(1-\alpha/2)$, and $h(n)=n-z\sqrt n$. For $\alpha=0.10$, $z\in(1.6448536269514727,\,1.6448536269514728)$, so $2<z^2<3$.

Let $\omega(n)=\log\Gamma(n)-\{(n-\tfrac12)\log n-n+\tfrac12\log(2\pi)\}$; $\omega(n)>0$ for every real $n>0$ (DLMF Eq. 5.6.1). For $s\in(0,1)$ let

$$L(s)=-\log(1-s)=\sum_{k\ge1}\frac{s^k}{k},\qquad g(s)=-s-\log(1-s)-\frac{s^2}{2}=\sum_{k\ge3}\frac{s^k}{k}.$$

For $n>z^2$, the substitution $y=n-u\sqrt n$, $s=u/\sqrt n$, gives the identity (S1.3) of the Supporting Information,

$$\Pr\{\mathrm{Gam}(n)\le n-z\sqrt n\}=\int_z^{\sqrt n}\phi(u)\exp\{-\omega(n)+E_n(u)\}\,du,\qquad E_n(u)=L(s)-n\,g(s). \tag{1}$$

(Derivation: $\log\{\sqrt n\,f_n(n-u\sqrt n)\}=\tfrac12\log n+(n-1)\log\{n(1-s)\}-n(1-s)-\log\Gamma(n)=-\tfrac12\log(2\pi)-\omega(n)+n\{s+\log(1-s)\}-\log(1-s)$, and $n\{s+\log(1-s)\}=-ns^2/2-n\,g(s)=-u^2/2-n\,g(s)$, where $f_n$ is the density of $\mathrm{Gam}(n)$.)

**Sign lemma** (proved in the Supporting Information). If $\sqrt3\le u<\sqrt n$, then $E_n(u)<0$.

## 2. Reduction to a bounded interval

Let $n>10^4$, $\tau=n^{-1/2}$, $\tau_0=0.01$, $U_1=4$ and $s_0=U_1\tau_0=0.04$. Then $\tau<\tau_0$ and $\sqrt n>100>U_1$. Define

$$\Delta(n)=\Pr\{\mathrm{Gam}(n)\le h(n)\}-\{1-\Phi(z)\}.$$

Since $1-\Phi(z)=\int_z^{\sqrt n}\phi+\{1-\Phi(\sqrt n)\}$, identity (1) gives

$$\Delta(n)=\int_z^{\sqrt n}\phi(u)\bigl(e^{-\omega(n)+E_n(u)}-1\bigr)\,du-\{1-\Phi(\sqrt n)\}\le\int_z^{\sqrt n}\phi(u)\bigl(e^{E_n(u)}-1\bigr)\,du,$$

because $e^{-\omega(n)}<1$ and $1-\Phi(\sqrt n)>0$. On $[U_1,\sqrt n)$, $u\ge4>\sqrt3$, so $E_n(u)<0$ by the sign lemma and the integrand is negative. Hence

$$\Delta(n)\le\int_z^{U_1}\phi(u)\bigl(e^{E_n(u)}-1\bigr)\,du. \tag{2}$$

## 3. An upper bound on $E_n$ on $[z,U_1]$

For $u\in[z,U_1]$, $s=\tau u\le\tau_0U_1=s_0$.

*Bound on $L$.* For $k\ge3$, $s^k/k\le s^k/3$, so
$$L(s)\le s+\frac{s^2}{2}+\frac13\sum_{k\ge3}s^k=s+\frac{s^2}{2}+\frac{s^3}{3(1-s)}\le s+\frac{s^2}{2}+\frac{s^3}{3(1-s_0)}.$$

*Bound on $g$.* All terms of the series of $g$ are positive, so $g(s)\ge s^3/3+s^4/4$.

*Combination.* With $s=\tau u$ and $n=\tau^{-2}$: $s=\tau u$, $s^2/2=\tau^2u^2/2$, $s^3/\{3(1-s_0)\}=\tau^3u^3/\{3(1-s_0)\}$, $n s^3/3=\tau u^3/3$ and $n s^4/4=\tau^2u^4/4$. Therefore

$$E_n(u)\le E^+(u):=\tau a(u)+\tau^2b(u)+\tau^3c(u),\qquad a=u-\frac{u^3}{3},\quad b=\frac{u^2}{2}-\frac{u^4}{4},\quad c=\frac{u^3}{3(1-s_0)}. \tag{3}$$

*Sign of $b$.* $b(u)=\tfrac{u^2}{4}(2-u^2)\le0$ for $u^2\ge2$, which holds on $[z,U_1]$ because $z^2>2$.

*Size of $E^+$.* $|a|\le u+u^3/3$, $|b|\le u^2/2+u^4/4$ and $c\ge0$, so with $\tau\le\tau_0$,
$$|E^+(u)|\le\tau P(u),\qquad P(u)=u+\frac{u^3}{3}+\tau_0\Bigl(\frac{u^2}{2}+\frac{u^4}{4}\Bigr)+\tau_0^2\frac{u^3}{3(1-s_0)}. \tag{4}$$
$P$ has non-negative coefficients, so it is increasing on $[z,U_1]$ and $|E^+(u)|\le\tau_0P(U_1)$ there.

## 4. Bound on the integral

*Exponential inequality.* For real $x$, Taylor's theorem with the Lagrange remainder gives $e^x=1+x+\tfrac12x^2e^{\xi}$ with $\xi$ between 0 and $x$, so
$$e^x-1\le x+\tfrac12x^2e^{\max(x,0)}. \tag{5}$$

Since $x\mapsto e^x-1$ is increasing, (3), (5) and (4) give, on $[z,U_1]$,
$$e^{E_n(u)}-1\le e^{E^+(u)}-1\le E^+(u)+\tfrac12E^+(u)^2e^{|E^+(u)|}\le \tau a+\tau^2b+\tau^3c+\tfrac12\tau^2P(u)^2e^{\tau_0P(U_1)}.$$

Multiplying by $\phi$, integrating over $[z,U_1]$ and using (2) and $\int_z^{U_1}b\phi\le0$:

$$\Delta(n)\le\tau\bigl(A+\tau Q_2+\tau^2C\bigr), \tag{6}$$
$$A=\int_z^{U_1}a\phi,\qquad Q_2=\frac{e^{\tau_0P(U_1)}}{2}\int_z^{U_1}P^2\phi,\qquad C=\int_z^{U_1}c\phi=\frac{1}{3(1-s_0)}\int_z^{U_1}u^3\phi.$$

Since $Q_2\ge0$, $C\ge0$ and $\tau<\tau_0$, the bracket in (6) is at most $A+\tau_0Q_2+\tau_0^2C$, which does not depend on $n$.

## 5. The integrals in closed form

Let $m_k=\int_z^{U_1}u^k\phi(u)\,du$. Since $\phi'(u)=-u\phi(u)$, integration by parts gives
$$m_0=\Phi(U_1)-\Phi(z),\qquad m_1=\phi(z)-\phi(U_1),\qquad m_k=z^{k-1}\phi(z)-U_1^{k-1}\phi(U_1)+(k-1)m_{k-2}\quad(k\ge2).$$

Then $A=m_1-m_3/3$, which simplifies to
$$A=\frac{(U_1^2-1)\phi(U_1)-(z^2-1)\phi(z)}{3},$$
$C=m_3/\{3(1-s_0)\}$, and, writing $P(u)^2=\sum_{k=2}^{8}p_ku^k$ (the coefficients follow by multiplying out (4); $P$ has no constant term), $\int_z^{U_1}P^2\phi=\sum_kp_km_k$.

## 6. Values

`py/arb_lower_limit.py` (Part 2) evaluates these expressions in ball arithmetic (Arb, 128 bits), with $z$ ranging over a ball that contains the enclosure above and with $\tau_0$, $s_0$ and $U_1$ exact. It also checks that the closed form of $A$ overlaps $m_1-m_3/3$ and that $z^2-2>0$ over the whole ball. The enclosures, rounded outwards, are

| quantity | enclosure |
|---|---|
| $A$ | $[-0.0579649544,\,-0.0579649543]$ |
| $Q_2$ | $\le1.13692236$ |
| $C$ | $\le0.16767372$ |
| $A+\tau_0Q_2+\tau_0^2C$ | $\le-0.04657896$ |

As a rough check without Arb: $\phi(z)\approx0.103136$ and $\phi(4)\approx1.3383\times10^{-4}$ give $A\approx(15\times1.3383\times10^{-4}-1.7055\times0.103136)/3\approx-0.057965$; and $\tau_0Q_2+\tau_0^2C\approx0.0114+0.0000168$, so the bracket is about $-0.04657$.

Hence, by (6), $\Delta(n)<0$ for every $n>10^4$, that is, $\Pr\{\mathrm{Gam}(n)\le h(n)\}<1-\Phi(z)=\alpha/2$. Together with the finite check for $3\le n\le10^4$ (Part 1 of the script) and $h(n)<0$ for $n\le2$, this proves the first statement of Lemma S1.8 at $\alpha=0.10$.

*Remark.* The split point $U_1=4$ and the threshold $10^4$ were chosen so that the crude bound $|a|\le u+u^3/3$ in (4) leaves a negative bracket; with $10^3$ in place of $10^4$ the bracket is positive.
