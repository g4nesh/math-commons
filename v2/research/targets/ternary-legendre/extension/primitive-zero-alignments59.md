# Counting relative alignments with a primitive zero at 59

The [projective census](singular59-census.md) now excludes the case of singular rows in a physical pair at 59. The conditional calculations below describe the local restrictions.

Let $X,Y$ be the two words of a ternary Legendre pair of period 59. Reduce their cube-root entries modulo two and fix $Y$. For each phase $\lambda\in\mathbb F_4^\times$ and shift $a\in\mathbb Z/59$, form
\[
 D_{\lambda,a}(Z)=Y(Z)-\lambda Z^aX(Z)\quad\text{in }R=\mathbb F_4[Z]/(Z^{59}-1).
\]
Among the 177 alignments, the number for which $D_{\lambda,a}$ vanishes at a primitive 59th root belongs to $\{0,1,2,177\}$. Each such difference vanishes on exactly one of the two primitive factors. These are necessary restrictions on a putative pair. The argument uses no orbit search. After the singular-row exclusion, the quotient has weight at least [25 in the one-alignment case](one-alignment59.md) and [29 in the two-alignment case](primitive-zero-quotients59.md).

Even if the coefficient conjugate of $Y$ is tested as well, [at most one orientation](shift-ratio.md) can give any primitive match against the fixed word $X$. This comparison uses no reversal. Conjugate reversal can be applied independently as a symmetry of the pair.

## The test at each factor

The order of 4 modulo 59 is 29, since $2^{29}\equiv-1\pmod{59}$ and 29 is prime. The primitive roots thus split into two Frobenius orbits of size 29. At either representative $z$, the residue field $K$ has $4^{29}=2^{58}$ elements. The involution $W^\dagger(Z)=\overline W(Z^{-1})$ acts on $W(z)$ by $u\mapsto u^{2^{29}}$, since this power inverts $z$ and squares the coefficients in $\mathbb F_4$. The [pair identity modulo two](two-changes.md#from-a-sparse-difference-to-a-reflection) gives
\[
  X(z)^{1+2^{29}}=Y(z)^{1+2^{29}}.
\]

If $X(z)=0$, then $Y(z)=0$ and all 177 differences vanish there. Otherwise the ratio $r=Y(z)/X(z)$ has norm one. The 177 elements $\lambda z^a$ are distinct because their two cyclic groups have relatively prime orders 3 and 59. They form the subgroup of order 177 in $K^\times$. An alignment exists at this factor exactly when $r^{177}=1$. In that case its phase and shift are unique.

## Disjointness of the two sets of alignments

Suppose one difference vanishes on both primitive factors. Its degree-at-most-58 representative must equal $cJ$, where $J=1+Z+\cdots+Z^{58}$ and $c\in\mathbb F_4$. Every word uses all three cube roots with multiplicities $19,20,20$ up to permutation. If $c\ne0$, some coefficient of $\lambda Z^aX$ equals $c$, giving a zero letter in $Y$. Thus $c=0$.

Reduction identifies the three actual cube roots bijectively with the nonzero field elements. The equality $Y=\lambda Z^aX$ would therefore give identical complex autocorrelations for the two rows. Each row would have autocorrelation $-1$ at all nonzero shifts and 59 at zero. Its integer Eisenstein autocorrelation polynomial would be $60-J$. Modulo two this polynomial is $J$. At each primitive factor it yields $X(z)^{1+2^{29}}=0$, so $X$ itself vanishes on both factors. That would make $X$ a constant word $c'J$, contradicting its composition.

Consequently the two sets of alignments are disjoint. If one factor has both row evaluations zero, the other supplies no alignment. In every other case there is at most one alignment per factor, and the subgroup test counts them.

## Ranks and agreements

The circulant rank over $\mathbb F_4$ is the rank of multiplication by $D_{\lambda,a}$ on $R$. The three field factors have degrees $1,29,29$. Each contributes its degree exactly when the corresponding evaluation is nonzero. The principal values $X(1)$ and $Y(1)$ are their respective deficient letters, since the other two multiplicities are even. Hence the principal contribution vanishes for exactly one phase, $\lambda=Y(1)/X(1)$, at every shift.

| Primitive factors on which the difference vanishes | Rank for that one phase | Rank for the other two phases |
|---|---:|---:|
| One | 29 | 30 |
| Zero | 58 | 59 |

In the 177-alignment case, exactly 59 differences have rank 29 and 118 have rank 30. The weight of each difference counts the disagreeing positions at that alignment, so the [short-difference bounds](asymmetric59-lift.md) apply individually to every alignment identified by the test. The [principal-sum calculation](primitive-zero-extension59.md) excludes 17 changes at rank 29. The [weight-17 completion](asymmetric59-weight17.md) excludes them at rank 30 as well. The weight-18 completion for [distinct](asymmetric59-weight18.md#the-rank-30-bound) and [matching](asymmetric59-weight18.md#the-rank-29-bound) deficits raises the minimum number of changes to 19 at both ranks.

The [lift to cyclotomic integers](primitive-zero-valuations59.md) shows that at most one of these alignments can match modulo four at a primitive place. An alignment of valuation five must change at least 32 positions.

In the 177-alignment case, [any one color determines its entire row partition](primitive-zero-colors59.md). All six color classes in the pair must therefore belong to different affine orbits with trivial stabilizers.
