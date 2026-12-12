# Powers of two in the Fourier discriminants at 59

Assume a period-59 ternary Legendre pair has **all windings even**
and its autocorrelation $H$ modulo two is **not the constant 1**.
The [identity test](unit-spectrum59.md) addresses this last hypothesis.
Use the [power polynomials](power-conjugates.md#conjugacy) $F_X,F_Y$
of degree 58. Both reduce to the square of the same irreducible
polynomial of degree 29 modulo two.

For any nonzero lag $s$, write $M_s$ for the number of agreements
in the first row and $D_s$ for its winding. Let
\[
        d=\min_{s\ne0}v_2(D_s),\qquad
        e=\min_{s\ne0}v_2(M_s-19),\qquad v_2(0)=\infty .
\]
Both minima are unchanged in the second row since $D_s$ and
$M_s-19$ both change sign. Then
\[
        \min(d,e)=1,\qquad
        v_2(\operatorname{Res}(F_X,F_Y))=58(1+e).
\]
If some winding is nonzero, both discriminants have valuation
$58d$. If all windings vanish, each polynomial is the square of
a monic integral polynomial of degree 29. The square roots have
odd discriminant and their resultant has valuation 29.

## Reduction and multiplicities

Fix $\zeta$ of order 59 and reduce it to $Z$ in
$\mathbb F_{2^{58}}$. The field $\mathbb Q(\zeta,\omega)$ is
unramified at two. Use the valuation at any place over two,
normalized by $v(2)=1$. Even windings make $H$ binary, since the
two directed difference counts away from agreement have the same
parity. They also make $M_s$ odd. Thus $H$ is invariant under
reversal, and $h=H(Z)$ is fixed by the $2^{29}$-power map.

The [singular-row exclusion](singular59-census.md) gives $h\ne0$.
If $h=1$, then $H=1$ because its principal value is 1 as well
and the binary cyclotomic polynomial is irreducible. So $h$ has
degree exactly 29. The powers at the nonprincipal frequencies
reduce to $H(Z^k)$. Successive doublings give the Frobenius
conjugates and $2^{29}=-1\bmod59$. Hence two frequencies have
equal reduction exactly when equal up to sign. Complementarity
gives the same residues for the other word.

## Three kinds of differences

For $k\ne0$, the [lag formula](skew-lags.md#the-parity-and-spectral-restrictions)
and $P_Y(k)=120-P_X(k)$ give
\[
\begin{aligned}
 P_X(k)-P_X(-k)&=3\sqrt{-3}\sum_{s\ne0}D_s\zeta^{ks},\\
 P_X(k)-P_Y(-k)&=3\sum_{s\ne0}(M_s-19)\zeta^{ks},\\
 P_X(k)-P_Y(k)&=2(P_X(k)-60).
\end{aligned}
\]
In the middle identity the constant term cancels since
$3\cdot59-120=3\cdot19$. For the first two sums, divide out the
largest common power of two in their integer coefficients if the
sum is not identically zero. Each remaining polynomial has zero
constant term and some odd coefficient, so it cannot vanish at
$Z^k$ by irreducibility of $1+\cdots+Z^{58}$. The first two
valuations are therefore $d,e$ respectively. The third valuation
is one since $h\ne0$. The first two expressions add to the third,
so at least one of $d,e$ equals one. Also $e$ is finite by the
[nonconstant agreement bound](affine59-search.md).

All remaining differences between distinct frequencies up to
sign are units at two. Thus for the resultant there are 58 factors
of each of the last two kinds, counted with their frequency indices.
For a nonreal autocorrelation the discriminant uses the first kind
29 times, each squared. For real autocorrelation the 29 distinct
powers each occur twice, with their set Galois invariant. This gives
integral square roots with separable reductions. Now $e=1$ and
the full resultant is the fourth power of the reduced one.

## Arithmetic controls

Run `python3 -IB power-valuations59.py`. The [checker](power-valuations59.py)
uses two single words, one with nonreal and one with real
autocorrelation. Two additional arrays of formal lag counts realize
$(d,e)=(1,2),(2,1)$ in the identities. No pair is asserted for the
controls. The checker evaluates exact polynomials by Newton sums.
It checks each predicted valuation $t$ independently by computing
the determinant of multiplication modulo a monic polynomial over
$\mathbb Z/2^{t+1}\mathbb Z$. Taking the entry of smallest valuation
in the current column as pivot allows elimination using only
inversion of an odd part.
