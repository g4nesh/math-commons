# A shared color determines the winding parities

Suppose the rows of a ternary Legendre pair of period 53 or 59
have a color in common after translation. The two colors need not
have the same name. Then **at least two undirected lags have odd
winding**. The assertion also holds if the two sets coincide after
reflection. In particular at 59 a pair with all windings even,
including any pair with a single nonreal lag up to sign, cannot have
such a color match. For all even windings at 59 there is also
[at most one match under any affine map](even-phase59.md#affine-matches).
This uses no quotient weight restriction.
At 53 the [sum over representative lags](shared-color-sum.md) also
forces different deficient letters once a shared majority color is
aligned and given the same name.

## The identity

Translate the rows and rotate each alphabet so that their shared set
$E$ carries 1 in both rows. On the other sites let $C$ mark where
the remaining letters agree and $S$ where they switch. Both are
nonempty by the affine-copy exclusions at [53](affine53-words.md)
and [59](affine59-search.md). Otherwise the rows are identical or
entrywise conjugate in this normalization. We will show
\[
 \boxed{\qquad D \equiv E^* C = C^* E \pmod 2 .\qquad}
\]
Here products are cyclic convolutions, star reverses indices and
the coefficient of $D$ at $j$ is the [winding](skew-lags.md)
of the first word at shift $j$. In particular the parity is the
parity of the number of transitions from the shared color to an
additional agreement at that shift.

Work first modulo $J=1+Z+\cdots+Z^{p-1}$ in characteristic two.
Since 2 is primitive modulo $p$, $K=\mathbb F_2[Z]/(J)$ is a field.
Every nonempty proper binary mask is nonzero in $K$. Use the algebra
$K[\omega]/(\omega^2+\omega+1)$ with basis $1,\omega$ over $K$.
This algebra need not be a field. The operation dagger reverses
positions and interchanges $\omega,\omega^2$.

Let $F,F'$ mark $\omega$ in the first and second words. The other
two masks are $J-E-F$ and $J-E-F'$. The phase polynomials become
\[
 X=\omega E+F,\qquad Y=\omega E+F',\qquad X+Y=F+F'=S.
\]
The [binary pair identity](two-changes.md) gives $XX^\dagger=YY^\dagger$.
Substitute $Y=X+S$ and divide by the binary unit $SS^*$. This gives
\[
 X/S+(X/S)^\dagger=1 .
\]
Write $b=E/S$, $f=F/S$. Comparing coefficients in the stated basis
gives $b=b^*$ and $f+f^*=1+b$. Hence
\[
 D=E^*F+F^*E=SS^* b(f+f^*)=E^*(S+E)=E^* C
 \quad\text{in } K .
\]
Neither factor vanishes. For the full cyclic identity the only
possible discrepancy is $J$. The two sides have even augmentation.
Indeed if $|E|$ is odd, $E$ is the deficient color and $F,F'$
have equal size. Then $|S|$ and $|C|$ are both even. As $p$ is odd
this rules out the discrepancy. Reversal gives the second equality.

The sum of the windings over one shift in each pair $\{j,-j\}$
is $|E||F|$ modulo two, since each unordered pair from the two colors
contributes once. This product is even. The nonzero parity mask
therefore has at least two undirected lags. With only one nonreal
lag all windings would be even. For a reflected color simply
conjugate and reverse the second row first. That operation preserves
its autocorrelations. General relative dilations are outside this
argument.

The [sum of squares calculation](shared-color-energy.md) also bounds
the winding magnitudes and the deviations of agreement counts from
$h-1$ in any row with a shared color.

## Recovering the mate

Given the first word and the normalized shared set, the only possible
extra agreement mask has primitive value $D/E^*$. The two binary
cyclic lifts are complements. At most one is disjoint from $E$.
This fixes the second row, since each site outside $E$ is either
unchanged or switched. Letter counts and the original integer lag
equations still have to hold.

The direct arguments at [winding ten](single-common59.md) and
[winding eight](single-common-eight59.md) give independent exclusions
under the single-lag hypothesis. The parity identity also covers
magnitudes two, four and six, and all patterns with no odd windings.

## Small checks

The [control](common-color-parity.py) builds the literal directed
difference counts for every word at periods 5 and 11 with prescribed
color sizes and a designated shared color. For each choice of $E$
it groups possible rows by their autocorrelations reduced modulo two.
It compares the winding parities for every unordered pair of distinct
rows in each group against independent binary overlaps. It also checks uniqueness of the
disjoint lift and reconstructs the extra agreement mask. The test
includes pairs that need not satisfy the full integer equations.

| Period | Rows | Conjugate pairs | Pairs with nonempty $C,S$ | Minimum odd lags up to sign for the latter |
|---:|---:|---:|---:|---:|
| 5 | 90 | 15 | 20 | 2 |
| 11 | 34,650 | 1,485 | 6,820 | 2 |

The conjugate controls have even winding throughout. This illustrates
why the affine-copy exclusions matter.

~~~sh
python3 -IB common-color-parity.py
~~~
