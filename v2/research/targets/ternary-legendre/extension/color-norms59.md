# Comparing color masks across two rows at period 59

Let $A$ be a binary color indicator in one row. Its **primitive norm** is the image of $AA^*$ modulo $J=1+Z+\dots+Z^{58}$ over $\mathbb F_2$, with star denoting reversal. Its cyclic coefficients before projection are the overlap counts at every lag modulo two.

In a period-59 ternary Legendre pair, **exactly 0, 3 or 5 of the nine cross-row comparisons can have equal primitive norms**. A single match forces equality of the two multisets of three norms.

* With exactly one [exceptional alignment](primitive-zero-alignments59.md), no reflection of a color set in the first row can be a color set in the second. The same holds for two exceptional alignments with different shifts. This argument covers 522 of the [528 normalized two-alignment operators](primitive-zero-quotients59.md). A [separate check for the remaining six](aligned59.md) extends the reflection exclusion to every pair with an exceptional alignment.
* If the corresponding condition holds after replacing the second row by its conjugate reversal, no translation can match a color across the rows.
* If both conditions hold, all nine comparisons fail. This conclusion compares one row to the other. It leaves open whether two norms within a row can coincide.

The [quotient criterion](color-quotient.md) extends the count to period 53 and gives a direct test at both lengths by inspecting the coefficient values of two quotients.

## Two roots determine the possibilities

Write $X,Y$ for the row polynomials in $\mathbb F_4[Z]/(Z^{59}-1)$. Use a bar for coefficientwise squaring and dagger for conjugate reversal. Work at the primitive components, where the [singular-row calculation](singular59-census.md) guarantees invertibility. Modulo two, the pair identity gives
\[
                   H=XX^\dagger=YY^\dagger.
\]
Define $T_X=XX^*$ and $T_Y=YY^*$ using ordinary reversal. Then
\[
                T_X\overline{T_X}=T_Y\overline{T_Y}=H\overline H.
\]
For $\lambda\in\mathbb F_4^\times$ the mask of $\lambda$ in $X$ is $A_\lambda=J+\lambda^{-1}X+\lambda\overline X$. The formula follows by evaluating the three possible letters at one site. Hence on the primitive components,
\[
 A_\lambda A_\lambda^*
      = H+\overline H+\lambda T_X+\lambda^{-1}\overline{T_X}.
\]
There is an identical formula for the masks $B_\mu$ of $Y$.

Suppose two such norms agree. At a primitive root $z$, the two elements $\lambda T_X$ and $\lambda^{-1}\overline{T_X}$ have the same sum and nonzero product as $\mu T_Y$ and $\mu^{-1}\overline{T_Y}$. They are roots of the same monic quadratic, including multiplicities. Their matching at $z$ holds at $z^{-1}$ because each product is reversal invariant. These roots represent both primitive factors, since $-1$ is a nonsquare and 4 generates the squares modulo 59. The matches therefore fall into the following two families.

| Equality at both primitive factors | Parameter | Matching labels |
|---|---|---|
| $T_Y=\eta T_X$ | $\eta\in\mathbb F_4^\times$ | $\mu=\lambda/\eta$ |
| $\overline{T_Y}=\eta T_X$ | $\eta\in\mathbb F_4^\times$ | $\mu=\eta/\lambda$ |

Each row of the table has at most one parameter by invertibility. Each such parameter gives all three matches in that row, since the common product also determines the other root. When both permutations occur, they coincide on just one letter, as the square map on the three letters is bijective. This proves the count $0,3,5$. A triple of identical norms within either row is impossible, since three distinct values of $\lambda T_X(z)$ cannot all solve one quadratic.

## The orientation of the matching map

Put $U=Y/X$. In the first family $UU^*=\eta$ at both primitive factors and $UU^\dagger=1$, giving $U=\eta\overline U$ there. Hence $V=\eta U$ is fixed by coefficient conjugation on the primitive part. Its unique binary lift of odd weight has norm one. The indicator formula gives
\[
                     B_{\lambda/\eta}=V A_\lambda
                     \quad\text{on the primitive components.}
\]
The principal values need not agree for differently sized colors. The second family gives the same rule for $Y^\dagger$ in place of $Y$, because $T_{Y^\dagger}=\overline{T_Y}$.

In the first family, a translation matching the indicated masks would imply $V=Z^t$ at the primitive factors. Indeed, every color mask is nonempty and proper, and $J$ is irreducible over $\mathbb F_2$ since 2 has order 58. Cancellation is valid. A monomial ratio on both factors would make the rows shifted phase copies up to a constant vector. A nonzero constant creates a zero letter, and [shifted phase copies are excluded](affine59-search.md). Thus a translation can occur only in the second family. Applying the same argument to $Y^\dagger$ shows a reflected match can occur only in the first.

If the first family holds and one alignment exists, $V(z)=\alpha z^a$ at some primitive root. Since $V$ has a binary lift, $V(z^2)=\alpha^2 z^{2a}$, giving a second alignment with the **same shift** on the other factor. The phases must differ, by the exclusion just proved. This gives the claimed reflection obstruction. The case of a translation follows by conjugate reversal of the second row.

## Other affine multipliers

Suppose a matched pair of masks of equal norm is related by $j\mapsto sj+t$ with $s\ne\pm1$. The equal sizes ensure equality of autocorrelations in the full binary ring, since any discrepancy is a multiple of $J$ and the zero-lag coefficients agree. The overlap parities are invariant under $s$ and negation. Together these generate all 58 nonzero multipliers, so the parity is constant on nonzero lags.

The sum over the 29 lags up to sign counts $\binom{|A|}{2}$ unordered pairs. For size 19 this is odd, forcing $AA^*=J$. For size 20 it is even, forcing $AA^*=0$. Both would give zero primitive norm, a contradiction. Thus in the first family an affine correspondence between the indicated colors must be a reflection. This applies in particular to the [four minimum quotient classes](hermitian59.md) after stripping the scalar. In the second family an affine correspondence must be a translation. This argument concerns equal-norm colors only.

## Checks

At period 11, the [control](color-norms59.py) fixes the deficient letter and centers its three sites. This gives 1,050 rows up to phase and translation. Of these, 10 are singular. The 1,040 units have 340 distinct autocorrelation profiles modulo two. Within each profile compare all unordered pairs of rows including self-comparisons. Of the 2,565 comparisons, 520 give zero matches, 1,805 give three and 240 give five. Direct mask comparisons agree with the two permutations in every case. After removing phase shifts and conjugate reversals of the same word, there are 250 translated and 250 reflected color matches, each of the required orientation. These are tests of the reduced equations.

At 59 the checker forms every normalized two-alignment operator and multiplies it by its ordinary reversal. The product is scalar on the primitive part exactly for the six operators with equal shifts.

~~~sh
python3 -IB color-norms59.py
~~~
