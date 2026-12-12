# A shared color and one nonreal lag at period 59

Suppose a ternary Legendre pair of length 59 has a single nonreal
autocorrelation lag up to sign. **If its absolute winding is ten,
no color in one row can be a translate of any color in the other.**
The [single-lag constraints](skew-lags.md) alone allow absolute
windings $2,4,6,8,10$. This test needs no quotient weight hypothesis.

## A short integral polynomial

Translate the rows and rotate their alphabets so the proposed shared
set $E$ carries 1 in both rows. A simultaneous dilation puts the skew
lag at 1. Work at a primitive complex root $z$ of order $p=59$ and let
star denote reversal. Use $h=20$, $e=|E|$ and let $a$ be the positive
winding magnitude. Use the [common-color decomposition](common-color-phase.md).
On the complement of $E$ write $+1,-1$ for $\omega,\omega^2$.
The two signed lists are $W+\delta,W-\delta$ with disjointly supported
$W,\delta$. At every nonprincipal frequency we have
\[
 E^* W=E W^*,\qquad
 3EE^*+WW^*+\delta\delta^*=4h,\qquad
 E^*\delta-E\delta^*=\pm2a(z-z^{-1}).
\]
For the third identity let $F,F'$ mark $\omega$ in the two rows.
The difference $F-F'$ is $\delta$ and the two skew determinants
$E^*F-EF^*$ and $E^*F'-EF'^*$ have opposite signs.

By [coprimality with the conjugate](skew-lags.md#a-cyclotomic-obstruction-at-both-periods),
$E$ and $E^*$ generate the unit ideal. Thus the first identity implies
$H=W/E$ is an algebraic integer in $\mathbb Z[z]$ and $H=H^*$.
Take an integral cyclic lift of $H$. It is symmetric since the
difference from its reversal is a multiple of the all-ones list and
has sum zero. The lift is unique up to adding that list. Consequently
\[
 V=(z-z^{-1})H=\sum_{j=1}^{29}v_j(z^j-z^{-j})
\]
has uniquely determined integer coefficients. They cannot all vanish.
That would force $W$ to be constant, hence zero since it vanishes on
$E$, contradicting the [common agreement bound](common-color-phase.md).

Write $w=W(1)$. The compositions give $w=0$ if $e=19$ and
$w\in\{0,1,-1\}$ if $e=20$. Reduction modulo $1-z$ sends $z$ to 1
in $\mathbb F_{59}$. Since $(z^j-z^{-j})/(z-z^{-1})$ is a sum of $j$
monomials, this gives
\[
  e\sum_j jv_j\equiv w\pmod{59}.
\]
Hence the sum is $0$ or $\pm3$ modulo 59. We may negate $V$ together
with $W$ by conjugating both alphabets.

## The pointwise bound

At frequency $1\le k\le29$ use
$\theta=2\pi k/59$, $u=\sin\theta$, $b=\sum_j v_j\sin(j\theta)$,
$H_k=b/u$, $A_k=|E(z^k)|^2$, $B_k=3+H_k^2$.
The squared imaginary part of $E^*\delta$ gives
\[
 A_k(4h-B_k A_k)\ge4a^2 u^2.
\]
The discriminant must therefore satisfy
\[
 m_k=h^2-a^2(3u^2+b^2)\ge0,\qquad
 A_k\le \frac{2h+2\sqrt{m_k}}{B_k}.
\]
Sum the first inequality over all nonzero frequencies. Sine
orthogonality gives
\[
  \sum_j v_j^2\le \frac{2h^2(p-1)}{pa^2}-3.
\]
At $a=10$ this gives an integer budget of four. Thus there are up to
four unit entries or one entry of magnitude two.

## Two final trace tests

The [integer check](single-common59.py) takes the first nonzero entry
positive. It finds 205,494 lists before the congruence and 10,614 after.
Only two pass all 29 discriminant tests. In each case $e=20$, and the
congruence fixes $w$.

Disjointness of $E,W$ and Parseval give
\[
 \sum_{k=1}^{29} A_k=\frac{e(p-e)}2,\qquad
 \sum_{k=1}^{29} H_k A_k=-\frac{ew}2.
\]
Apply the pointwise upper bound to the positive terms in
$\sum_k(1+rH_k)A_k$. Dropping negative terms preserves an upper bound.

| Nonzero entries | $w$ | $r$ | Required sum | Strict upper bound |
|---|---:|---:|---:|---:|
| $v_3=1$ | 1 | $-1$ | 400 | 306 |
| $v_{27}=v_{29}=1$ | $-1$ | 0 | 390 | 362 |

Both contradictions are strict. The computation uses rational
intervals for sine by Machin's formula and the alternating series,
then outward integer square roots. The scale is $10^8$ and the error
allowance per sine is two units at that scale. Every discarded list
violates a necessary inequality even with these allowances.

~~~sh
python3 -IB single-common59.py
~~~
