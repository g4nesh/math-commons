# Linear relations among Fourier powers at 53

Let $P(k)$ be one row's [Fourier powers](power-conjugates.md) at
the 52 nonprincipal frequencies. Write $S$ for the set of lag classes
up to sign with odd [winding](skew-lags.md), equivalently even
agreement count. Both rows of a ternary Legendre pair have the same
$S$. Multiplication by 23 acts on the classes since $23^2=-1$
modulo 53. A class is a square if either representative is a square.

* If $23S\ne S$, the rational rank of the powers is **at least 49**.
  If also an odd number of members of $S$ are squares, the rank is **52**.
* If $S$ is nonempty and proper and $23S=S$, the rank is at least 37,
  or at least 40 when $|S|/2$ is odd.
* A pair has rank at least 16. Rank below 28 requires the signed
  winding to be $1,1,-1,-1$ repeated in multiplicative order, up to
  cyclic rotation. In this case every two distinct color transforms
  in a row are coprime, and each is coprime to its own conjugate.

The first two statements hold for single words with counts $(17,18,18)$.
The last uses pair restrictions. These necessary conditions do not
settle existence. The coprimality proof also gives a general exclusion
over 7 for binary masks of either color size.

## Exact rank rule

Index lags by $s=2^j\bmod 53$. Set $b_j=M(s)-17$, $d_j=D(s)$,
where $M$ counts agreements and $D$ is signed winding. These sequences
satisfy $b_{j+26}=b_j$, $d_{j+26}=-d_j$,
$b_j\equiv d_j\pmod2$ and $\sum_{j=0}^{25} b_j=0$.
The last equation counts within-color ordered pairs. Let $b(T),d(T)$
use coefficients indexed by $0\le j<26$.

A rational relation $\sum a_kP(k)=0$ holds precisely when
$\sum_{j=0}^{51}a_{2^j}T^j$ vanishes modulo every active
cyclotomic factor $\Phi_m$. Add the indicated dimensions over
all active orders to obtain the rank.

| Order $m$ | Dimension | Inactive exactly when |
|---|---:|---|
| 1 | 1 | Never |
| 2 | 1 | $b(-1)=0$ |
| 4 | 2 | $d(i)=0$ |
| 13 | 12 | $b_j+b_{j+13}=0$ for $0\le j<13$ |
| 26 | 12 | $b_j-b_{j+13}=c(-1)^j$ for $0\le j<13$ for one integer $c$ |
| 52 | 24 | $d_{j+2}=-d_j$ for all $j$ |

Indeed, with $\zeta=e^{2\pi i/53}$ and $\omega=e^{2\pi i/3}$,
the lag identity gives
\[
  2P(k)=3\sum_{s\ne0}\big(M(s)-53+\sqrt{-3}D(s)\big)\zeta^{ks}.
\]
As in the [calculation at 59](power-relations59.md), the nontrivial
powers of $\zeta$ are a basis over $\mathbb Q(\omega)$. Thus the
coefficient list must annihilate both lag lists $M-53,D$ by
multiplicative convolution. In $\mathbb Q[T]/(T^{52}-1)$ their
polynomials are
\[
  (1+T^{26})\left(b(T)-36\sum_{j=0}^{25}T^j\right),
  \qquad (1-T^{26})d(T).
\]
Use the product of the six cyclotomic fields. For order 13 the
folded coefficients must all coincide, hence vanish by their zero
sum. For order 26 the folded list must be a multiple of
$\Phi_{26}=\sum_{j=0}^{12}(-T)^j$. For order 52,
$\Phi_{52}=\Phi_{26}(T^2)$ can divide $d(T)$ only with quotient
of degree at most one, yielding the indicated pattern including
the zero case. For relations on both rows with lists $a,a'$ use
$a_k-a'_k+\sum_\ell a'_\ell/26$ in the rule, since
$P_Y(k)=108-P_X(k)$ and $\sum_k P_X(k)=52\cdot54$.
The combined rank stays the same.

## Consequences of parity

The size of $S$ is [even](skew-lags.md). Losing order 13 forces
$23S=S$ since $2^{13}=-23$. Losing order 26 does too, since odd
$c$ would put exactly one of every two paired classes in $S$,
giving size 13. Losing order 52 makes the parity pattern 2-periodic,
so $S$ is empty or full by evenness. An odd number of squares in
$S$ makes $b(-1)=2\sum_{j\text{ even}}b_j$ nonzero and the real
part of $d(i)$ odd. This proves the first bound. For nonempty proper
$S$ at least one of orders 13 and 26 is present, since losing both
would make $b_j$ proportional to $(-1)^j$, with constant parity.
When $23S=S$ each occupied pair contains one square. This gives
the second bound.

For a pair, [all-even winding is excluded](even-windings53.md).
Full $S$ forces orders 2 and 4. If order 52 is absent, 13 or 26
must occur, since otherwise both lag lists would be invariant under
multiplication by $2^4$, contradicting [distinct powers](power-conjugates.md).
Thus the rank in this branch is 16 or 28.

## The missing order 52

Write $d_j$ as repetitions of $a,b,-a,-b$ with both $a,b$ odd.
Here $b$ without a subscript denotes the second winding. Put
\[
 U(k)=\sum_{j=0}^{51}b_j\zeta^{k2^j},\qquad
 V(k)=\sqrt{-3}\sum_{j=0}^{51} d_j\zeta^{k2^j}.
\]
Both are real. Opposite powers are $54+3(U(k)\pm V(k))/2$, hence
$|U(k)|+|V(k)|\le36$. Write $\chi$ for the quadratic character
extended by zero and $\Gamma=\sum_s\chi(s)\zeta^s$, with
$\Gamma^2=53$. The value $|V|$ is constant on each quadratic class.
The average of $U$ on the squares is
$\Gamma\sum_{0\le j<26,\ j\text{ even}}b_j/13$, by averaging
each root over its quadratic class. The average on nonsquares is
its negative. The sum in this expression is odd. Consequently
\[
                  |V(k)|\le36-\sqrt{53}/13 .
\]
Parseval gives mean square $159(a^2+b^2)/2$ over the 52 frequencies,
so $a^2+b^2<18$. Rotating the four entries leaves only
$(1,\pm1),(1,\pm3)$. For the cyclic convolution $c=D*D$ on
additive positions, $D(0)=0$, the coefficients are constant on each
quadratic class. Direct sums give the following values, where
$V(k)^2=A+B\chi(k)\Gamma$ follows by transforming $-3c$.

| $a,b$ | $c_0$ | $c_1$ | $c_2$ | $A$ | $B$ |
|---|---:|---:|---:|---:|---:|
| $1,1$ | -52 | -1 | 3 | 159 | 6 |
| $1,-1$ | -52 | 3 | -1 | 159 | -6 |
| $1,3$ | -260 | -29 | 39 | 795 | 102 |
| $1,-3$ | -260 | -17 | 27 | 795 | 66 |

The last two violate the bound since
$795+66\sqrt{53}>(36-\sqrt{53}/13)^2$ already using
$\sqrt{53}>36/5$. The first two are rotations of one another.
In particular $D(\zeta)^2=-53\pm2\Gamma$, with quadratic norm
$53\cdot7^2$.

## A binary mask obstruction over 7

For **any** binary mask $x$ of length 53 and weight $w=17$ or 18,
$x(\zeta)$ has no prime divisor above 7. To see this, reduce at such
a prime. The order of 7 modulo 53 is 26. If $x$ vanishes at one
primitive root then it vanishes at all 26 roots indexed by the
same quadratic class, by Frobenius. On the other class the Fourier
multiplier of convolution by $\chi$ is constant $\pm2$ modulo 7
since $53\equiv4$. At frequency zero it vanishes. Inverting the
transform gives a common sign in
\[
              (\chi*x)_j\equiv\pm2(x_j-w/53)\pmod7.
\]
As an integer this coefficient has parity $w-x_j$. For $w=17$,
its absolute value is at least 5 outside the mask and 4 inside.
For $w=18$ the minima are 2 and 7 respectively. But
$\chi*\chi=53\delta_0-\mathbf1$ and $\chi$ is even, so
$\sum_j (\chi*x)_j^2=w(53-w)$. This would require
$1172\le612$ or $1022\le630$.

Finally let $E,F,G$ denote the three color transforms at $\zeta$.
In the missing-order case a common prime divisor of two transforms,
or of one and its conjugate, divides
$\bar E F-E\bar F=D(\zeta)$ by the [winding identity](skew-lags.md)
and its cyclic variants. Its rational characteristic must be
7 or 53. The binary mask argument excludes 7, and reduction at
$\zeta=1$ excludes 53 by the three class sizes.

## Checks

Run `python3 -IB power-relations53.py`. Three formal directed count
profiles have $M(s)=17+[s=\pm1]-[s=\pm t]$ for $s\ne0$, with
$D(1)=D(t)=1$ extended by oddness and zero elsewhere. For
$t=2,4,23$ the ranks are 52, 49, 40. The [length-53 word](conjugate.md)
has rank 52. These controls assert no physical mate. The script
compares integer elimination in the $\zeta^s,\omega\zeta^s$ basis
with polynomial remainders and checks the convolution table, bounds
and mask inequalities.
