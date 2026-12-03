# Error bounds for `rig_exp`, `rig_log` and `rig_log1p`

This note proves the error bounds of the exponential, the logarithm and $\log(1+d)$ used in the independent base-R check of the computer-assisted proofs. The functions are in `R/07_rigor_lib.R`. The note is the complete version of the condensed proof of Lemma E3 in notes/error_bounds_R.tex. Every constant in that proof is derived here, with the intermediate arithmetic shown, so that each one can be checked by hand or with a few lines of R.

The bounds are quoted as multiples of $u = 2^{-53}$. In the notation below, $\mathrm{fl}(\cdot)$ is the computed result of one floating-point operation.

---

## 0. Assumptions and tools

**(A1) Basic operations** (notes/error_bounds_R.tex, Section 1). Addition, subtraction, multiplication, division and the square root on doubles follow IEEE 754 binary64 with rounding to nearest. The computed value is the exact result when that is a double. Otherwise it is $x(1+\delta)+\eta$, where $x$ is the exact result, $|\delta|\le u$, $|\eta|\le 2^{-1075}$, and $\eta\ne 0$ only for subnormal results. `floor`, `ceiling`, the absolute value, the change of sign and comparisons are exact. Sums and products of integer-valued doubles below $2^{53}$ are exact.

Three consequences of (A1) are used repeatedly:

- *Monotonicity.* Rounding to nearest is monotone. If $x\le y$ exactly, then $\mathrm{fl}(x)\le\mathrm{fl}(y)$.
- *Powers of two.* Multiplying or dividing a double by $2^k$ is exact when the result is a normal double.
- *Small sums are exact.* Every double is a multiple of $2^{-1074}$. So the exact sum or difference of two doubles is also a multiple of $2^{-1074}$, and when its absolute value is below $2^{-1022}$ it is itself a double. Additions therefore never produce an $\eta$: an addition is either exact or $(A+B)(1+\delta)$.

**Notation.** $\gamma_n = nu/(1-nu)$ for $nu<1$. A product of $n$ factors $(1+\delta_i)$ with $|\delta_i|\le u$ lies in $[1-\gamma_n, 1+\gamma_n]$.

**Lemma E1 of notes/error_bounds_R.tex** (accumulation of rounding errors) is used in three parts:

- **(a)** A chain of $n$ products or quotients, none of whose results is subnormal (hypothesis (H)), has relative error at most $\gamma_n$.
- **(b)** Non-negative terms $x_k$ are added in any order. The computed $k$-th term is $x_k(1+\vartheta_k)$, with $\vartheta_k$ coming from at most $m_k$ rounding factors, and the term passes through $n_k$ additions. Then $|\hat S - S|\le\gamma_M S$ with $M=\max_k(m_k+n_k)$.
- **(c)** Without (H), $\hat p_j = p_j(1+\vartheta_j)+\varepsilon_j$ with $|\vartheta_j|\le\gamma_j$. If every factor after the first result below $2^{-1022}$ has $|\hat f|\le 1$ (and every divisor has $|\hat f|\ge 1$), then $|\varepsilon_j|\le j\,2^{-1075}(1+\gamma_j)$.

The proof of (b) expands the summation tree as $\hat S=\sum_k \hat x_k\prod(1+\delta)$, with at most $n_k$ factors for term $k$. If a computed term carries an absolute part as well, $\hat x_k = x_k(1+\vartheta_k)+\varepsilon_k$, the same expansion gives

$$|\hat S - S| \le \gamma_M S + \sum_k |\varepsilon_k|(1+\gamma_{n_k}). \tag{0.1}$$

This is how parts (b) and (c) are combined below.

---

## 1. Statement (Lemma E3 of notes/error_bounds_R.tex)

Assume (A1). The functions `rig_exp`, `rig_log` and `rig_log1p` of `R/07_rigor_lib.R` use only the following:

- the operations of (A1);
- comparisons, including `findInterval` against a table of powers of two;
- `floor`;
- multiplication and division by exact powers of two.

They return

- `rig_exp(x)` $= e^{x}(1+\eta)$ with $|\eta|\le 35u$, for doubles $-700<x<700$;
- `rig_log(x)` $= (\log x)(1+\eta)$ with $|\eta|\le 38u$, for doubles $x\ge 2^{-1022}$ (positive normal doubles). The result is exactly $0$ at $x=1$;
- `rig_log1p(d)` $= \log(1+d)\,(1+\eta)$ with $|\eta|\le 41u$, for doubles $d>-1$ with $d=0$ or $|d|\ge 2^{-1000}$. The result is exactly $0$ at $d=0$.

In particular $|\eta|\le 64u = 2^{-47}\approx 7.1\times10^{-15}$ for all three. Outside these domains the functions stop through `stopifnot`. They never return a value outside the domains.

The proof assumes only (A1) and the correct execution of the code by the R interpreter and the processor, including the exact reading of integer literals below $2^{53}$. Apart from these, it uses only elementary facts:

- the Taylor series of $e^a$ and of $\operatorname{atanh}$;
- Gregory's series for $\arctan$;
- $\log 2 = 2\operatorname{atanh}(1/3)$;
- $\pi/4=\arctan(1/2)+\arctan(1/3)$;
- the mean value theorem;
- Sterbenz's lemma: if $y/2\le x\le 2y$ then $x-y$ is exact.

---

## 2. The algorithms as implemented

### 2.1 Powers of two (`rig_pow2_tab`, `rig_pow2`)

The table `rig_pow2_tab` holds $2^k$ for $k=-1022,\dots,1023$ at index $k+1023$. It is built by repeated doubling and halving starting from $1$. Every intermediate value is a normal double, so every entry is exact. The constant `rig_u` is the table entry $2^{-53}$, and `rig_half` $=1/2$ is an exact quotient.

### 2.2 The constants $\log 2$ and $\pi$ (`fp_*`, `rig_const`)

**Representation.** A number is a vector of seven "limbs" $v_1,\dots,v_7$, with value $v_1+\sum_{i\ge 2} v_i\,2^{-20(i-1)}$ and $0\le v_i<2^{20}$ for $i\ge 2$. Numbers therefore lie on the grid $2^{-120}$. The functions are:

- `fp_int`: an integer.
- `fp_mul`: multiplication by a positive integer $m<2^{20}$, with carries.
- `fp_add`: addition.
- `fp_sub`: subtraction, $A\ge B$.
- `fp_div`: division by a positive integer $d<2^{12}$ by long division, limb by limb. The result is the floor on the grid; the ceiling is obtained when `up = TRUE` and the remainder is non-zero. Each limb quotient $q$ is first proposed as `floor(cur / d)` and then corrected until $qd\le \mathrm{cur}<(q+1)d$ holds as an integer comparison.
- `fp_norm_chk`: checks after every operation that each limb is an integer in range.

Every limb operation involves integers below $2^{53}$, so it is exact under (A1).

**$\log 2$ (`fp_ln2`, $J=37$).** The series is

$$\log 2 = 2\operatorname{atanh}(1/3)=\sum_{j\ge0}\frac{2}{(2j+1)\,3^{2j+1}},$$

with positive terms. With $T_0=2/3$ and $T_j=T_{j-1}/9$, the code adds $T_j/(2j+1)$ for $j\le 37$.

- The lower bound rounds every division down.
- The upper bound rounds every division up, then adds a bound on the tail, $\sum_{j>J}\le\frac98\cdot\frac{2}{(2J+3)3^{2J+3}}$ (consecutive terms have ratio at most $1/9$). The tail is computed as $\lceil\lceil T_J/9\rceil/(2J+3)\rceil\cdot 9$, divided by $8$ and rounded up.

All operations are monotone, so the two results enclose $\log 2$.

**$\pi$ (`fp_atan_inv`, `fp_pi`).** By the addition theorem for the tangent, $(1/2+1/3)/(1-1/6)=1$, so $\pi = 4\{\arctan(1/2)+\arctan(1/3)\}$. Gregory's series $\arctan x=\sum_{n\ge0}(-1)^n x^{2n+1}/(2n+1)$ is summed with consecutive terms paired. Each pair is positive:

$$x=\tfrac12:\ \frac{12j+11}{2^{4j+3}(4j+1)(4j+3)},\qquad x=\tfrac13:\ \frac{32j+26}{3^{4j+3}(4j+1)(4j+3)}.$$

For example, at $x=1/3$: $x^{4j+1}\{(4j+3)-x^2(4j+1)\}/\{(4j+1)(4j+3)\}$ with $(4j+3)-(4j+1)/9=(32j+26)/9$.

The series alternates with decreasing magnitudes. So, after the pairs $j\le J$,

$$0\le\arctan x-\textstyle\sum_{j\le J}\text{pair}_j\le x^{4J+5}/(4J+5).$$

The code uses $J=31$ for $x=1/2$ and $J=20$ for $x=1/3$. The lower bound rounds down and truncates. The upper bound rounds up and adds $\lceil x^{4J+5}\rceil/(4J+5)$, rounded up. `fp_pi` multiplies the sum by $4$.

**Conversion to doubles (`rig_const`).** Write $l=(l_1,\dots,l_7)$ and $h$ for the lower and upper bounds of $\log 2$.

- The code checks $l_1=0$ and $l_i=h_i$ for $i=1,\dots,5$ (with the current code, $l$ and $h$ differ only in limb 7: $258789$ and $258829$).
- It sets
  $$\ell_1=(l_2\,2^{20}+l_3)/2^{40},\qquad \ell_2=(l_4\,2^{20}+l_5)/2^{80}.$$
  The numerators are integers below $2^{40}$ and the divisors are table entries, so both are exact doubles. Their values are $\ell_1=762123384785\cdot2^{-40}$ and $\ell_2=891099531747\cdot2^{-80}\approx7.371\times10^{-13}$, so $0\le\ell_2<2^{-40}$.
- `rig_ln2_hi` and `rig_ln2_lo` are $\ell_1$ and $\ell_2$.

For $\pi$, with lower and upper bounds $P_{\rm lo},P_{\rm hi}$:

- The code checks $P_{{\rm lo},1}=3$ and that limbs 1 to 6 of $P_{\rm hi}-P_{\rm lo}$ are zero (the actual width is $276\cdot2^{-120}$).
- It takes the first 51 fraction bits of $P_{\rm lo}$ as $t_{51}=l_2\,2^{31}+l_3\,2^{11}+\lfloor l_4/2^9\rfloor$, and the 52nd bit as $b=\lfloor l_4/2^8\rfloor-2\lfloor l_4/2^9\rfloor$ (here $l_i$ are the limbs of $P_{\rm lo}$).
- It returns $\hat\pi=3+(t_{51}+b)/2^{51}$ (`rig_pi`).

`rig_inv_ln2` $=\mathrm{fl}(1/\mathrm{fl}(\ell_1+\ell_2))$ is used only to choose the integer $k$ in `rig_exp`.

### 2.3 The series $2\operatorname{atanh}$ (`rig_atanh2`)

Input: a double $\hat t$. The function computes:

1. $a=|\hat t|$; **check** $a\le 3/16$;
2. $a_2=\mathrm{fl}(a\cdot a)$;
3. $p_0=a$ and $S=a$;
4. for $j=1,\dots,12$: $p_j=\mathrm{fl}(p_{j-1}a_2)$ and $S\leftarrow\mathrm{fl}(S+\mathrm{fl}(p_j/(2j+1)))$;
5. return $2S$ with the sign of $\hat t$.

Doubling and negation are exact. The target is $2\operatorname{atanh}(\hat t)=2\,\mathrm{sign}(\hat t)\sum_{j\ge0}a^{2j+1}/(2j+1)$.

### 2.4 Logarithm (`rig_log`)

1. **Check** that $x$ is finite and $x\ge2^{-1022}$.
2. $e=$ `findInterval(x, rig_pow2_tab)` $-1023$. This uses comparisons only and gives $2^e\le x<2^{e+1}$, $e\in[-1022,1023]$.
3. $m=x/2^e$, exact because $m\in[1,2)$ is normal. **Check** $1\le m<2$.
4. If $m>1.4$ (a branch threshold whose exact value does not matter), set $m\leftarrow m/2$ and $e\leftarrow e+1$. Both are exact. Now $m\in(0.7,1.4]$ and $|e|\le 1024$.
5. $\mathit{lm}=$ `rig_atanh2`$\big(\mathrm{fl}((m-1)/\mathrm{fl}(m+1))\big)$, using $\log m=2\operatorname{atanh}\{(m-1)/(m+1)\}$.
6. Return $\mathrm{fl}\big(\mathrm{fl}(\mathrm{fl}(e\ell_1)+\mathrm{fl}(e\ell_2))+\mathit{lm}\big)$.

### 2.5 $\log(1+d)$ (`rig_log1p`)

**Check** that $d$ is finite, $d>-1$, and $d=0$ or $|d|\ge2^{-1000}$. Then:

- if $-1/4\le d\le 3/8$: return `rig_atanh2`$\big(\mathrm{fl}(d/\mathrm{fl}(2+d))\big)$, using $\log(1+d)=2\operatorname{atanh}\{d/(2+d)\}$, because $(1+t)/(1-t)=1+d$ for $t=d/(2+d)$;
- otherwise: return `rig_log`$(\mathrm{fl}(1+d))$.

### 2.6 Exponential (`rig_exp`)

1. **Check** that $x$ is finite and $-700<x<700$.
2. $k=\lfloor \mathrm{fl}(\mathrm{fl}(x\iota)+1/2)\rfloor$, with $\iota=$ `rig_inv_ln2`.
3. $\hat r=\mathrm{fl}\big(\mathrm{fl}(x-\mathrm{fl}(k\ell_1))-\mathrm{fl}(k\ell_2)\big)$. **Check** $|\hat r|\le 3/8$.
4. $a=|\hat r|$, $t_0=1$, $s=1$. For $j=1,\dots,16$: $t_j=\mathrm{fl}(\mathrm{fl}(t_{j-1}a)/j)$ and $s\leftarrow\mathrm{fl}(s+t_j)$. In R, `t * a / j` evaluates left to right, so these are two roundings.
5. $\hat e=s$ if $\hat r\ge0$, otherwise $\hat e=\mathrm{fl}(1/s)$.
6. Return $\hat e\cdot 2^k$, with $2^k$ taken from the table.

---

## 3. Error accounting

The computations in this section can be reproduced with base R in double precision. Every quantity is either an exact rational or is computed as a multiple of $u$, to far more digits than the margins require.

### 3.1 Constants

**$\log 2$.** The limbs show $l\ge\ell_1+\ell_2$, because $l=\ell_1+\ell_2+l_6\,2^{-100}+l_7\,2^{-120}$. They also show $h=\ell_1+\ell_2+h_6\,2^{-100}+h_7\,2^{-120}<\ell_1+\ell_2+2^{-80}$, because each limb is below $2^{20}$. Since $l\le\log2\le h$,

$$0\le \eta_L:=\log 2-\ell_1-\ell_2<2^{-80}. \tag{3.1}$$

**$\pi$.** The width check gives $\pi-P_{\rm lo}<2^{-100}$, because only limb 7 (weight $2^{-120}$, value $<2^{20}$) can be non-zero. Write $P_{\rm lo}=3+t_{51}2^{-51}+b\,2^{-52}+\rho$ with $0\le\rho<2^{-52}$.

- If $b=0$: $\hat\pi\le P_{\rm lo}\le\pi$, and $\pi-\hat\pi<2^{-52}+2^{-100}$.
- If $b=1$: $\hat\pi-2^{-52}\le P_{\rm lo}\le\pi<P_{\rm lo}+2^{-100}<\hat\pi+2^{-100}$.

In both cases

$$|\pi-\hat\pi|\le 2^{-52}+2^{-100}<1.5\cdot2^{-52}\le u\pi,$$

because $u\pi=1.5708\cdot2^{-52}$. $\hat\pi$ is an exact double, since $t_{51}+b<2^{51}$ and $3+n\,2^{-51}\in[3,4)$ has ulp $2^{-51}$. The constant $\hat\pi$ is not used by the three functions; it is used by the callers in $\log(2\pi n)$ and $\sqrt{2\pi}$.

**$\iota$.** $\mathrm{fl}(\ell_1+\ell_2)=(\log2-\eta_L)(1+\delta)$, and the division adds one more rounding. So $\iota$ is within $3u$ of $1/\log 2$ in relative terms. With the current code, $\iota$ is in fact the double nearest to $1/\log 2$. Only the bound on $k$ below depends on $\iota$.

### 3.2 The series $2\operatorname{atanh}$ (`rig_atanh2`)

Let $a=|\hat t|\le3/16$ and $S_\infty(a)=\operatorname{atanh}(a)=\sum_{j\ge0}a^{2j+1}/(2j+1)$, $S_{12}(a)=\sum_{j\le12}a^{2j+1}/(2j+1)$.

**(i) Rounding: $\gamma_{26}$.** The value $\hat p_j/(2j+1)$ is computed from $a^{2j+1}/(2j+1)$ with these roundings:

- $j$ factors from the rounding of $a_2$, because $a_2$ enters $p_j$ $j$ times;
- $j$ from the multiplications;
- one from the division ($2j+1$ is an exact integer).

That makes $m_j=2j+1$. Term $j\ge1$ is added at step $j$ and passes through steps $j,\dots,12$, so $n_j=13-j$. Term $0$ (exactly $a$) passes through $12$ additions. So

$$m_j+n_j=2j+1+13-j=j+14\le 26\ (j=12),\qquad m_0+n_0=12,$$

and Lemma E1(b) gives the relative rounding error $\gamma_{26}=26u/(1-26u)=26.0000000000001\,u$ (to 13 decimal places).

**(ii) Truncation: $4.3331\times10^{-5}u$.** The truncation error satisfies

$$0\le S_\infty-S_{12}=\sum_{j\ge13}\frac{a^{2j+1}}{2j+1}\le\frac{a^{27}}{27}\cdot\frac1{1-a^2},$$

and $S_\infty\ge a$. So the relative truncation error is

$$\tau_A\le\frac{a^{26}}{27(1-a^2)}\le\frac{(3/16)^{26}}{27\,(1-9/256)}=4.8107\times10^{-21}=4.3331\times10^{-5}\,u.$$

The value is the same, to the digits shown, if $3/16$ is replaced by $(3/16)(1+3u)$. This is below the $5\times10^{-21}$ stated in notes/error_bounds_R.tex.

**(iii) Subnormal intermediate values: at most 169 contributions, $1.6117\times10^{-4}u$.** For small $a$, the powers $a(a_2)^j$ can fall below $2^{-1022}$ or underflow to zero. For example, for $a\approx2^{-55}$ the power $a^{25}$ underflows. Lemma E1(c) applies because:

- every factor of the chain $p_j=\mathrm{fl}(p_{j-1}a_2)$ satisfies $a_2\le(9/256)(1+u)<1$;
- every divisor $2j+1$ is at least $1$.

The absolute error of the $j$-th computed term has three parts:

- *Chain and division.* Term $j$ is the result of $j+1$ operations ($j$ multiplications and one division). By Lemma E1(c), its error relative to the exact value for the computed factor $a_2$ has an absolute part of at most $(j+1)\,2^{-1075}(1+\gamma_{j+1})$.
- *The factor $a_2$ itself.* If $a_2$ is subnormal, then $a_2=a^2+\eta_0$ with $|\eta_0|\le2^{-1075}$. If $a_2$ is normal, its error is the relative factor already counted in (i). In the subnormal case, by the mean value theorem, since $a\le1$ and $a_2,a^2\le1$,
  $$|a\,a_2^{\,j}-a\,(a^2)^j|\le j\,a\,\max(a_2,a^2)^{j-1}|\eta_0|\le j\,2^{-1075}.$$
  After the division by $2j+1$ (factor $(1+\delta)/(2j+1)\le1$), this is still at most $j\,2^{-1075}$.
- *Total per term.* $(j+1)(1+\gamma_{j+1})+j\le(2j+1)(1+\gamma_{13})$ in units of $2^{-1075}$.

The additions add no $\eta$ (§0). By (0.1), the absolute errors of the terms reach $\hat S$ multiplied by at most $1+\gamma_{12}$. Counting $j=0$ as well (that term is exact, so this overcounts), the total is

$$E_A\le\sum_{j=0}^{12}(2j+1)\cdot2^{-1075}(1+\gamma_{13})(1+\gamma_{12})=169\cdot2^{-1075}(1+\gamma_{13})(1+\gamma_{12}),$$

since $\sum_{j=0}^{12}(2j+1)=13^2=169$. The smallest $a$ that occurs (§3.3, §3.4) is $a_{\min}=2^{-55}$ in `rig_log` and $a_{\min}=2^{-1002}$ in `rig_log1p`. Relative to $S_\infty\ge a\ge a_{\min}$:

$$\sigma_A=\frac{E_A}{a_{\min}}\le169\cdot2^{-73}(1+\gamma_{13})(1+\gamma_{12})=1.7894\times10^{-20}=1.6117\times10^{-4}\,u\quad(a_{\min}=2^{-1002}),$$

and $169\cdot2^{-1020}$, which is negligible, for $a_{\min}=2^{-55}$. This is the "subnormal share" below $2\times10^{-4}u$ in notes/error_bounds_R.tex. Adding the truncation error:

$$\tau_A+\sigma_A\le 4.3331\times10^{-5}u+1.6117\times10^{-4}u=2.0450\times10^{-4}u\le2.05\times10^{-4}u.$$

Together, (i) to (iii) give

$$S_\infty(1-\tau_A)(1-\gamma_{26})-E_A\ \le\ \hat S\ \le\ S_\infty(1+\gamma_{26})+E_A,$$

so

$$\Big|\frac{\hat S}{S_\infty(a)}-1\Big|\le \gamma_{26}+\tau_A+\sigma_A. \tag{3.2}$$

**(iv) Input error: $2.0729u$.** In both uses, $\hat t=\mathrm{fl}(n/\mathrm{fl}(q))$, where:

- the numerator $n$ is exact: $m-1$ by Sterbenz's lemma, since $m\in[1/2,2]$, or $d$ itself;
- the denominator $q$ is $m+1$ or $2+d$;
- both operations have normal results (§3.3, §3.4).

Hence $\hat t=t(1+\delta_2)/(1+\delta_1)=t(1+\theta_t)$ with $|\theta_t|\le(1+u)/(1-u)-1=2u/(1-u)\le\gamma_2$, and $\hat t$ has the sign of $t$. Let $a_m=\max(|t|,|\hat t|)\le(3/16)/(1-\gamma_2)$, using the check on $|\hat t|$. By the mean value theorem, since $\operatorname{atanh}'(s)=1/(1-s^2)$,

$$|\operatorname{atanh}\hat t-\operatorname{atanh}t|\le\frac{|\hat t-t|}{1-a_m^2}\le\frac{\gamma_2|t|}{1-a_m^2}.$$

Divide by $|\operatorname{atanh}t|\ge|t|$. The relative error from the input is

$$\rho\le\frac{\gamma_2}{1-a_m^2}=\frac{2}{1-9/256}\,u\,(1+O(u))=\frac{512}{247}u\,(1+O(u))=2.0729\,u.$$

**(v) Combination: $\varepsilon_m$.** By (3.2) and (iv), the returned value is $2\operatorname{atanh}(t)\,(1+\varphi)$ with

$$|\varphi|\le\varepsilon_m:=\frac{(1+\rho)(1+\gamma_{26})}{1-(\tau_A+\sigma_A)}-1.$$

This form bounds both $(1+\rho)(1+\gamma_{26}+\sigma_A)-1$ and $1-(1-\rho)(1-\gamma_{26}-\tau_A-\sigma_A)$. In units of $u$:

$$\varepsilon_m=\frac{(\rho+\gamma_{26}+\rho\gamma_{26})+(\tau_A+\sigma_A)}{1-(\tau_A+\sigma_A)}=2.0728745+26.0000000+0.0002045+O(u)=28.0730790\,u.$$

Hence

$$\varepsilon_m\le 28.0731\,u\le28.074\,u. \tag{3.3}$$

If the rounded values $2.073u$ and $2.05\times10^{-4}u$ are used instead, the same formula gives $28.0732\,u$, which is also below $28.074u$. The bound does not depend on $a$ (only $a_{\min}$ enters), so it remains valid as $t\to0$. If $\hat t=0$, every step gives $0$ exactly.

**Which constant is used later.** The rounded bound $28.074u$ is sufficient in §3.3 to obtain $37.18u$ (see the remark there).

### 3.3 Logarithm (`rig_log`)

**Range reduction.** The table lookup, $m=x/2^e$, the halving of $m$ and $e+1$ are exact (§2.4). Further:

- *Sterbenz.* $m\in(0.7,1.4]\subset[1/2,2]$, so $m-1$ is exact by Sterbenz's lemma.
- *Spacing.* $m$ is a multiple of $2^{-53}$ (the ulp in $[1/2,1)$ is $2^{-53}$, and in $[1,2)$ it is $2^{-52}$), so $m\ne1$ gives $|m-1|\ge2^{-53}$.
- *Size of $t$.* Since $m+1\le2.4$, the exact $t=(m-1)/(m+1)$ satisfies $t=0$ or $|t|\ge2^{-53}/2.4=1.67\cdot2^{-55}$. The computed $\hat t$ is then at least $2^{-55}$ in absolute value (monotonicity), so $a_{\min}=2^{-55}$ and all operations producing $\hat t$ have normal results.
- *The check passes.* $|t|\le\max(0.3/1.7,\,0.4/2.4)=0.1765<3/16$, so the check in `rig_atanh2` passes.

By §3.2, $\mathit{lm}=\log m\,(1+\varphi)$ with $|\varphi|\le\varepsilon_m$. Moreover, by the check $|\hat t|\le 3/16$,

$$|\log m|\le2\operatorname{atanh}\big((3/16)(1+3u)\big)=\log(19/13)+O(u)=0.3794896\le0.37949.$$

This bound is conservative: for $m\in(0.7,1.4]$, $|\log m|\le-\log0.7=0.3567$.

**Case $e=0$.** $\mathrm{fl}(0\cdot\ell_1)=\mathrm{fl}(0\cdot\ell_2)=0$, $0+0=0$, and $0+\mathit{lm}=\mathit{lm}$ exactly. So the relative error is at most $\varepsilon_m\le28.074u$. For $x=1$: $m=1$, $\hat t=0$, and the result is exactly $0$.

**Case $e\ne0$ ($1\le|e|\le1024$).**

- $A=\mathrm{fl}(e\ell_1)$ is exact: $\ell_1=M\,2^{-40}$ with $M=762123384785<2^{40}$, and $|eM|\le1024\cdot2^{40}=2^{50}<2^{53}$.
- $B=\mathrm{fl}(e\ell_2)$ is also exact: $\ell_2\,2^{80}=891099531747<2^{40}$, so $e\ell_2\,2^{80}$ is an integer below $2^{50}$. The accounting below nevertheless keeps one rounding, $B=e\ell_2+\beta$ with $|\beta|\le u|e|\ell_2\le u|e|2^{-40}$.
- $C=\mathrm{fl}(A+B)=(A+B)(1+\delta_c)$, and $\mathrm{res}=\mathrm{fl}(C+\mathit{lm})=(C+\mathit{lm})(1+\delta_r)$.

No result in this stage is subnormal: $|A|\ge\ell_1>0.69$, $|B|\ge\ell_2>7\times10^{-13}$, $\mathit{lm}$ is $0$ or above $2^{-55}$ in absolute value, and $|C+\mathit{lm}|$ is close to $|\log x|\ge0.31$.

Exactly,

$$\log x=e\log2+\log m=A+e\ell_2+e\eta_L+\log m$$

by (3.1). Let $F=C+\mathit{lm}$. Then

$$F-\log x=\delta_c(A+B)+\beta-e\eta_L+\varphi\log m,$$

and, since $|A+B|=|e|(\ell_1+\ell_2+\beta/e)\le|e|\log2\,(1+u)$,

$$|F-\log x|\le K:=u|e|\log2(1+u)+u|e|2^{-40}+|e|2^{-80}+\varepsilon_m\cdot0.37949.$$

For $|e|\ge1$,

$$|\log x|\ge|e|\log2-0.37949\ge|e|(\log2-0.37949)=0.3136572\,|e|.$$

Write $\varepsilon=|\mathrm{res}-\log x|/|\log x|$. Since $\mathrm{res}-\log x=(F-\log x)+\delta_rF$ and $|F|\le|\mathrm{res}|/(1-u)\le|\log x|(1+\varepsilon)/(1-u)$,

$$\varepsilon\le\frac{u+K/|\log x|}{1-u}\le\frac{1}{1-u}\Big(u+\frac{\log2\,(1+u)\,u+2^{-40}u+2^{-80}+\varepsilon_m\cdot0.37949}{0.31365}\Big).$$

The terms proportional to $|e|$ are divided by $0.31365|e|$; the last term is divided by $|\log x|\ge0.31365$. In units of $u$, with $2^{-80}=2^{-27}u=7.45\times10^{-9}u$ and $\varepsilon_m\le28.0731u$ from (3.3), the numerator is

$$0.6931472+9.1\times10^{-13}+7.45\times10^{-9}+28.0731\times0.37949=11.34661,$$

and

$$\varepsilon\le1+11.34661/0.31365+O(u)=37.1760\,u\le37.18\,u.$$

With the unrounded divisor $\log2-0.37949=0.3136572$ the value is $37.1752\,u$. If $0.3795$ is used in place of $0.37949$ (in the numerator and in the divisor $\log2-0.3795$), the result is $37.1772\,u$. Both are at most $37.18\,u$.

*Remark (rounded constants).* Inserting the rounded values $28.074u$ for $\varepsilon_m$ and $0.3795$ for the bound on $|\log m|$ (in the numerator and in the divisor $\log2-0.3795$) in the last display gives $37.1784\,u\le37.18\,u$, so the statement of the bound with these rounded constants is a valid chain of inequalities.

**Bound for `rig_log`.** $\max(28.074u,\,37.18u)=37.18u\le38u$.

### 3.4 $\log(1+d)$ (`rig_log1p`)

**Branch $-1/4\le d\le3/8$.** Here:

- $2+d\in[1.75,2.375]$;
- $|t|=|d|/(2+d)\le\max(0.25/1.75,\,0.375/2.375)=0.1579<3/16$;
- $\log(1+d)=2\operatorname{atanh}(t)$ exactly.

The numerator $d$ is exact and both operations have normal results, so §3.2 (iv) applies with $|\theta_t|\le\gamma_2$. If $d=0$, then $\hat t=0$ and the result is exactly $0$. Otherwise $|d|\ge2^{-1000}$, so

$$|t|\ge2^{-1000}/2.375=1.68\cdot2^{-1002}.$$

The computed $\hat t$ is normal and at least $2^{-1002}$ (monotonicity), which gives $a_{\min}=2^{-1002}$. This is the case in which the subnormal share $\sigma_A=1.6117\times10^{-4}u$ of §3.2 (iii) matters; it is already included in $\varepsilon_m$. So the relative error is at most $\varepsilon_m\le28.074u$.

**Branch $d<-1/4$ or $d>3/8$.** Let $w=\mathrm{fl}(1+d)$.

- For $d\in(-1,-1/2]$, $w$ is exact by Sterbenz's lemma ($|d|/2\le1\le2|d|$), and $w\ge2^{-53}$ because the largest double below $1$ is $1-2^{-53}$.
- Otherwise, $w=(1+d)(1+\delta_7)$ with $|\delta_7|\le u$, and $w$ is a finite normal double.

In every case $w\ge2^{-1022}$, so `rig_log` applies: $\mathrm{res}=\log w\,(1+\varepsilon_L)$ with $|\varepsilon_L|\le37.18u$ (§3.3, both cases).

Exactly, $\log(1+d)=\log w-\log(1+\delta_7)$, where

$$|\log(1+\delta_7)|\le-\log(1-u)=u(1+u/2+\dots)\le1.0001u.$$

In this branch,

$$|\log(1+d)|\ge\min\big(\log(11/8),\,-\log(3/4)\big)=\min(0.318454,\,0.287682)=0.287682\ge0.28768.$$

Then $|\mathrm{res}-\log(1+d)|\le\varepsilon_L|\log w|+1.0001u$ with $|\log w|\le|\log(1+d)|+1.0001u$. So

$$\frac{|\mathrm{res}-\log(1+d)|}{|\log(1+d)|}\le\varepsilon_L\Big(1+\frac{1.0001u}{0.28768}\Big)+\frac{1.0001u}{0.28768}=37.18u+3.4764u+O(u^2)=40.6564\,u\le40.66\,u.$$

If $0.2876$ is used for $0.28768$, as in notes/error_bounds_R.tex, the result is $40.6574u\le40.66u$.

**Bound for `rig_log1p`.** $\max(28.074u,\,40.66u)=40.66u\le41u$.

### 3.5 Exponential (`rig_exp`)

**(i) The integer $k$: $|k|\le1010$.** Since $-700<x<700$ and rounding is monotone, $\mathrm{fl}(x\iota)\le\mathrm{fl}(700\iota)$. With the current constant, $\mathrm{fl}(700\iota)=1009.8865\ldots$; in general $700\iota\le700(1+3u)/\log2<1009.9$. Then $\mathrm{fl}(\mathrm{fl}(x\iota)+1/2)\le1010.39$, so $k\le1010$, and symmetrically $k\ge-1010$. It follows that:

- $k\ell_1$ is exact: $|kM|\le1010\cdot2^{40}<2^{50}$;
- $k\ell_2$ is exact: $|k|\cdot891099531747<2^{50}$, a multiple of $2^{-80}$;
- $|k\ell_2|<1010\cdot2^{-40}<2^{-30}$.

**(ii) The reduced argument: $0.7501u$ (notes/error_bounds_R.tex quotes $0.751u$).** Let $r_1=\mathrm{fl}(x-k\ell_1)$, $B=\mathrm{fl}(k\ell_2)$, $\hat r=\mathrm{fl}(r_1-B)$, and

$$r^*:=x-k\log2=x-k\ell_1-k\ell_2-k\eta_L.$$

Write $r_1=(x-k\ell_1)(1+\delta_1)$, $B=k\ell_2(1+\delta_2)$, $\hat r=(r_1-B)(1+\delta_3)$. Here $\delta_2=0$ by (i), and $\delta_1=0$ by the remark below, but the accounting keeps them. Then

$$\hat r-r^*=\delta_1(x-k\ell_1)-\delta_2k\ell_2+\delta_3(r_1-B)+k\eta_L.$$

From the check $|\hat r|\le3/8$:

- $|r_1-B|\le(3/8)/(1-u)\le(3/8)(1+2u)$;
- $|r_1|\le(3/8)/(1-u)+2^{-30}(1+u)$;
- $|x-k\ell_1|\le|r_1|/(1-u)\le(3/8+2^{-30})(1+3u)/(1-u)$.

Hence, adding $3\cdot2^{-1075}$ for possible subnormal results (subtractions with subnormal results are in fact exact, §0, so this is conservative),

$$|\Delta r|:=|\hat r-r^*|\le u\frac{(3/8+2^{-30})(1+3u)}{1-u}+u2^{-30}+u\tfrac38(1+2u)+1010\cdot2^{-80}+3\cdot2^{-1075}.$$

In units of $u$, with $1010\cdot2^{-80}=1010\cdot2^{-27}u=7.53\times10^{-6}u$:

$$0.375+9.3\times10^{-10}+9.3\times10^{-10}+0.375+7.53\times10^{-6}+O(u)=0.7500075\,u\le0.7501\,u\le0.751\,u.$$

Then $e^{\hat r}=e^{r^*}e^{\Delta r}$, and

$$|e^{\Delta r}-1|\le|\Delta r|e^{|\Delta r|}\le0.7501u(1+u).$$

*Remark ($r_1$ and $B$ are exact).* $B$ is exact by (i). For $r_1$:

- If $k=0$, then $r_1=x$.
- If $k\ne0$, then $\mathrm{fl}(\mathrm{fl}(x\iota)+1/2)\ge1$ or $<0$. This forces $|\mathrm{fl}(x\iota)|\ge1/2-2^{-54}$, hence $|x|\ge0.3465>1/4$. So $x$ is a multiple of $2^{-54}$, and $x-k\ell_1$, with $k\ell_1$ a multiple of $2^{-40}$, is a multiple of $2^{-54}$.
- If $|x-k\ell_1|\ge1/2$, then $|r_1|\ge1/2$ by monotonicity, and $|\hat r|\ge\mathrm{fl}(1/2-2^{-30})>3/8$. The check would then stop the function. So $|x-k\ell_1|<1/2$.
- A multiple of $2^{-54}$ below $2^{-1}$ in absolute value is a double, so $r_1$ is exact.

With $\delta_1=\delta_2=0$, the bound of (ii) becomes $0.3750075u$. The lemma does not use this sharpening.

**(iii) The series: $\gamma_{33}$.** Here $a=|\hat r|\le3/8$, and $t_j$ is computed from $a^j/j!$ with $2j$ roundings (one multiplication and one division per step; $j$ is an exact integer). Term $j\ge1$ passes through $17-j$ additions (steps $j,\dots,16$), and term $0$ (exactly $1$) through $16$. So

$$m_j+n_j=2j+17-j=j+17\le33\ (j=16),$$

and Lemma E1(b) gives the relative rounding error $\gamma_{33}$.

**(iv) Truncation: $1.4832\times10^{-6}u$.** The truncation error satisfies

$$0\le e^a-\sum_{j\le16}\frac{a^j}{j!}\le\frac{a^{17}}{17!}\sum_{i\ge0}\Big(\frac a{18}\Big)^i=\frac{a^{17}}{17!}\cdot\frac{18}{18-a}\le\frac{(3/8)^{17}}{17!}\cdot\frac{18}{17.625}=1.6467\times10^{-22}.$$

Relative to $e^a\ge1$, this gives $\tau_E\le1.6467\times10^{-22}=1.4832\times10^{-6}u$. notes/error_bounds_R.tex quotes "$<2\times10^{-22}$".

**(v) Subnormal values in the series: at most 272 contributions.** For small $a$ the terms $t_j$ may fall below $2^{-1022}$. The chain for $t_j$ consists of $2j$ operations:

- multiplications by $a\le3/8<1$;
- divisions by $j\ge1$.

So Lemma E1(c) gives an absolute error at most $2j\cdot2^{-1075}(1+\gamma_{2j})$ for term $j$. By (0.1), the total is at most

$$\sum_{j=1}^{16}2j\cdot2^{-1075}(1+\gamma_{32})(1+\gamma_{16})=272\cdot2^{-1075}(1+\gamma_{32})(1+\gamma_{16})<2^{-1066},$$

since $272<512=2^9$. Relative to $s\ge1$, this is below $2^{-1013}u$, which is negligible against the margin in (vii).

**(vi) Reciprocal and scaling.** The computed $s$ lies in $[1,\,e^{3/8}(1+\gamma_{33})]$. If $\hat r<0$, then $\hat e=\mathrm{fl}(1/s)=(1/s)(1+\delta_4)$, which is normal. In both branches $\hat e\in[0.68,1.46]$, because $e^{\pm3/8}=1.455,\ 0.687$. With $|k|\le1010$, the result $\hat e\,2^k$ lies in $[0.68\cdot2^{-1010},\,1.46\cdot2^{1010}]$. That interval is inside the normal range, so the scaling is exact. Exactly, $2^ke^{r^*}=2^ke^{x-k\log2}=e^x$.

**(vii) Combination: $34.76u$.** For $\hat r\ge0$, the result is $e^x\,e^{\Delta r}(1-\tau')(1+\vartheta)$ (up to the negligible part from (v)), with $0\le\tau'\le\tau_E$ and $|\vartheta|\le\gamma_{33}$. For $\hat r<0$, it is $e^x\,e^{\Delta r}(1+\delta_4)/\{(1-\tau')(1+\vartheta)\}$. Both are bounded by

$$\Big|\frac{\mathrm{res}}{e^x}-1\Big|\le\frac{(1+0.7501u(1+u))(1+u)}{(1-\gamma_{33})(1-\tau_E)}-1.$$

The lower side gives the same number. In units of $u$:

$$0.7501+1+33+1.48\times10^{-6}+O(u)=34.75010\,u\le34.76\,u.$$

The part from (v), below $2^{-1013}u$, does not change this. With $0.751u$ in place of $0.7501u$, the value is $34.751u\le34.76u$.

**Bound for `rig_exp`.** $34.76u\le35u$.

### 3.6 Conclusion

| Function | Proved bound | Stated in the lemma |
|---|---|---|
| `rig_exp` | $34.76u$ | $35u$ |
| `rig_log` | $\max(28.074u,\ 37.18u)$ | $38u$ |
| `rig_log1p` | $\max(28.074u,\ 40.66u)$ | $41u$ |

All are at most $64u=2^{6}\cdot2^{-53}=2^{-47}=7.105\times10^{-15}$. The constant `rig_eps_impl` in the code is $64u$. The callers use the bound $\varepsilon_f=10^{-12}$, and the code checks $\varepsilon_f\ge$ `rig_eps_impl` at load time.

### 3.7 Constants of the condensed proof

| Constant | Meaning | Derived in | Recomputed value |
|---|---|---|---|
| $\ell_1,\ell_2$ | double-double $\log 2$ | §2.2, §3.1 | $762123384785\cdot2^{-40}$, $891099531747\cdot2^{-80}$; $0\le\log2-\ell_1-\ell_2<2^{-80}$ |
| $\hat\pi$ | double for $\pi$ | §3.1 | $\lvert\pi-\hat\pi\rvert\le2^{-52}+2^{-100}<1.5\cdot2^{-52}\le u\pi=1.5708\cdot2^{-52}$ |
| $\lvert k\rvert\le1010$ | range of $k$ | §3.5 (i) | $\mathrm{fl}(700\iota)=1009.8865$ |
| $0.751u$ | $\lvert\hat r-(x-k\log2)\rvert$ | §3.5 (ii) | $0.7500075u$ ($\le0.7501u\le0.751u$); $0.3750075u$ with exact $r_1,B$ |
| $\gamma_{33}$ | rounding in the exp series | §3.5 (iii) | $\max_j(j+17)=33$ |
| $2\times10^{-22}$ | exp truncation | §3.5 (iv) | $1.6467\times10^{-22}=1.4832\times10^{-6}u$ |
| 272 | subnormal contributions, exp | §3.5 (v) | $\sum_{j=1}^{16}2j=272$; total $<2^{-1066}$ |
| $34.76u$ | exp | §3.5 (vii) | $34.75010u$ |
| $\gamma_{26}$ | rounding in the atanh series | §3.2 (i) | $\max_j(j+14)=26$ |
| $5\times10^{-21}$ | atanh truncation | §3.2 (ii) | $4.8107\times10^{-21}=4.3331\times10^{-5}u$ |
| 169 | subnormal contributions, atanh | §3.2 (iii) | $\sum_{j=0}^{12}(2j+1)=169$ |
| $2\times10^{-4}u$ | subnormal share | §3.2 (iii) | $1.6117\times10^{-4}u$ ($a_{\min}=2^{-1002}$); with truncation $2.0450\times10^{-4}u$ |
| $\gamma_2$, $2.073u$ | input error of $\hat t$ | §3.2 (iv) | $\gamma_2/(1-a_m^2)=2.0729u$ ($=512/247\,u$ to first order) |
| $28.074u$ | $2\operatorname{atanh}$ | §3.2 (v) | $28.0730790u$ ($\le28.0731u$) |
| $0.3795$ | bound on $\lvert\log m\rvert$ | §3.3 | $\log(19/13)=0.3794896$ |
| $37.18u$ | log, $e\ne0$ | §3.3 | $37.1760u$ (with $\varepsilon_m\le28.0731u$; $37.1784u$ with the rounded $28.074u$ and $0.3795$) |
| $1.0001u$ | effect of rounding $1+d$ | §3.4 | $-\log(1-u)=1.0000000u$ |
| $0.2876$ | bound on $\lvert\log(1+d)\rvert$ | §3.4 | $-\log(3/4)=0.287682$ |
| $40.66u$ | log1p, outer branch | §3.4 | $40.6564u$ |

---

## 4. Domains, hypothesis (H), subnormal results, underflow to zero

**Domain checks in the code.** Every check is a `stopifnot`, so a violation stops the computation and nothing is returned.

| Function | Check | Role in the proof |
|---|---|---|
| `rig_exp` | $x$ finite, $-700<x<700$ | $\lvert k\rvert\le1010$; normal result (§3.5 (i), (vi)); $e^{-700}=9.86\times10^{-305}>2^{-1022}$ |
| `rig_exp` | $\lvert\hat r\rvert\le3/8$ | series bounds $a\le3/8$; exactness of $r_1$ |
| `rig_log` | $x$ finite, $x\ge2^{-1022}$ | exact range reduction; $\lvert e\rvert\le1024$ |
| `rig_log` | $1\le m<2$ | confirms the table lookup |
| `rig_log1p` | $d$ finite, $d>-1$, $d=0$ or $\lvert d\rvert\ge2^{-1000}$ | $a_{\min}=2^{-1002}$ in the series branch; $w=\mathrm{fl}(1+d)\ge2^{-53}$ in the outer branch |
| `rig_atanh2` | $\lvert\hat t\rvert\le3/16$ | truncation and input-error bounds |
| `fp_norm_chk`, the limb checks in `rig_const` | integrality and range of limbs; agreement of limbs | (3.1) and the bound on $\lvert\pi-\hat\pi\rvert$ |

Callers enforce the domains in turn: `rig_exp_ok` for the exponential, and checks on the arguments of `rig_log` and `rig_log1p` in the calling functions.

**Hypothesis (H).** Inside the three functions, (H) is not imposed by a check, and it is not needed. Where intermediate results can fall below $2^{-1022}$, Lemma E1(c) is used instead:

- in the chains of `rig_atanh2` (factor $a_2<1$, divisors $2j+1\ge1$);
- in the chain $t_j$ of `rig_exp` (factor $a\le3/8$, divisors $j\ge1$).

Their absolute contributions are bounded in §3.2 (iii) and §3.5 (v). Every other operation in the three functions has a result that is exact, normal or zero:

- range reduction and scaling by powers of two: exact with normal results;
- $\hat t$, $m+1$, $2+d$, $1+d$, $1/s$: normal;
- the combination stage of `rig_log`: normal or zero;
- additions and subtractions: exact whenever their result is below $2^{-1022}$ (§0).

**Underflow to zero.** A product or quotient whose exact value is below $2^{-1075}$ in absolute value rounds to zero. So does one equal to $2^{-1075}$, which rounds to even. In both cases the error is $|\eta|\le2^{-1075}$, so this is covered by (A1) and by Lemma E1(c). In particular, terms of the atanh series that underflow to zero for small $a$ are included in the count of 169, and terms of the exp series in the count of 272. Once a chain value is zero, later multiplications give zero exactly.

**The boundary case.** An exact product slightly below $2^{-1022}$ can round up to the normal number $2^{-1022}$. Its relative error is then up to $u/(1-u)$ rather than $u$. In the three functions this can happen only inside the two series chains. There the rounding is written as an absolute error $\eta$ with $|\eta|<2^{-1075}$ and $\delta=0$, which is how Lemma E1(c) counts it. Because all factors of these chains are at most $1$ in absolute value at every step (and all divisors at least $1$), the bound of Lemma E1(c) holds whichever step first produces such an error. Outside the chains, every relative rounding factor $1+\delta$ in §3 is applied to a result that is either exact or at least $2^{-1002}$ in absolute value, far from the boundary.

---

## 5. Checks that are not part of the proof

The following comparisons support the implementation but are not used in the proof.

- `rig_selftest_elementary()` in `R/07_rigor_lib.R` is called by `R/07a_rigor_ratio1e4.R`. It compares `rig_exp`, `rig_log1p` and `rig_log` with R's `exp`, `log1p` and `log` at 60,000 points each: uniform and small arguments, and the branch points $-1/4$ and $3/8$ of `rig_log1p`. The maximum relative differences, printed in `output/07a_rigor_ratio1e4.txt` (line 2), are $8.9\times10^{-16}$, $7.8\times10^{-16}$ and $6.7\times10^{-16}$, i.e. about $8.0u$, $7.0u$ and $6.0u$. These differences include the error of R's own functions.
- A comparison with an 80-digit decimal reference, at about 70,000 arguments per function, found maximum relative errors of $6.53u$ (exp), $5.55u$ (log) and $6.72u$ (log1p). The arguments included the extremes of the domains, arguments near the branch points and near $1$, and powers of two. These are within the proved $35u$, $38u$ and $41u$. The scripts for this comparison are not distributed with the repository.
- Evaluated with the current code, the constant $\hat\pi$ equals R's `pi`, and $\iota$ equals R's `1/log(2)`.
- The exactness of $r_1$ and $B$ (remark in §3.5 (ii)) was confirmed at $3\times10^5$ arguments: $r_1+k\ell_1=x$ and $x-r_1=k\ell_1$ hold exactly, $B\,2^{80}$ is an integer, and $\max|k|=1010$.
- Arguments outside the domains, such as `rig_exp(700)`, `rig_log(1e-310)` and `rig_log1p(4.9e-324)`, stop the functions.
