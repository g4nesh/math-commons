# Period-59 quotients with one exceptional alignment

If exactly one relative shift and phase makes the difference vanish at a primitive factor modulo two, **the quotient of the two words has at least 25 nonzero coefficients**. With [two exceptional alignments](primitive-zero-quotients59.md) the bound is 29. Both statements concern the quotient in the quaternary cyclic ring. The Hamming distance in the exceptional alignment counts the nonzero coefficients of $(U+1)X$, which may differ from the weight of $U+1$.

The [single-alignment census](one-alignment59.txt) counts all algebraic possibilities after normalization. Each phase gives every odd weight from 25 through 59. A [color norm argument](color-norms59.md) rules out every reflected match of a color set across the two rows in this case. Realization by physical words remains open.

| Principal value of $U$ | Quotients | Minimum weight | Number at the minimum | Minimum weight of $U+1$ |
|---|---:|---:|---:|---:|
| $1$ | 536,870,736 | 25 | 290 | 24 |
| $\omega$ | 536,870,736 | 25 | 29 | 26 |
| $\omega^2$ | 536,870,736 | 25 | 29 | 26 |

## Normalization and coverage

By the [singular-row exclusion](singular59-census.md), both row polynomials are units in $\mathbb F_4[Z]/(Z^{59}-1)$. The integer autocorrelation identity reduces to $XX^\dagger=YY^\dagger$ in this ring, where dagger conjugates and reverses the coefficients. Thus $U=Y/X$ is a Hermitian unit. A [primitive alignment](primitive-zero-alignments59.md) exists on a factor precisely when the corresponding value of $U$ is a monomial $\lambda z^a$.

Use the [orthogonal projectors](primitive-zero-quotients59.md#primitive-projectors-and-the-normalization) $E,F,J$ with $J$ the all-ones vector. If needed, dilate both words by a nonsquare to put the exceptional factor at $E$. Multiply $Y$ by the inverse of the unique aligning monomial, so $EU=E$. The remaining primitive value is a norm-one element of $\mathbb F_{2^{58}}$. It has a unique binary lift $V$ of odd weight because 2 has order 58 modulo 59. This lift satisfies $VV^*=1$, where star reverses the coefficients. The full normalized quotient is
\[
                 U=E+FV+vJ,\qquad v=U(1)\in\{1,\omega,\omega^2\}.
\]
The principal value $v$ is 1 exactly when the deficient letters agree in this alignment.

The [binary norm-one group](binary-unitary-census59.md) is cyclic of order $n=2^{29}+1=536{,}870{,}913$. Remove the subgroup of order $177$ consisting of shifts of $1$ and the two nonzero quadratic period masks. Its primitive values are precisely the monomials. Every other $V$ gives exactly one exceptional alignment, and every choice of $V,v$ gives a distinct normalized quotient by the three projections. Thus each phase has $n-177$ choices. We retain all images under square dilations.

## Two enumerations

Let $S$ be the nonzero square mask. The [enumerator](one-alignment59.cpp) uses two traversals.

* The first visits all powers of a verified generator $g$, skipping the exponents divisible by $n/177$. At $v=1$ we have $U=1+F(V+1)$. Since $F=1+S+\omega(J+1)$ and $J(V+1)=0$, the two binary planes of $U$ in the basis $1,\omega$ are $V+SV+S$ and $V+1$. Changing $v$ adds $(v+1)J$.
* The second takes the $n/59$ powers of $g^{59}$ and all 59 shifts of each. The two subgroup orders are coprime. The three representatives of order dividing three and all their shifts are omitted. This traversal advances both planes of $FV$ by cyclic multiplication and adds $E$ and $vJ$ directly.

The receipt starts with the period and number of components per phase. Each subsequent row records a phase code $1,2,3$ for $1,\omega,\omega^2$, the weights of $U$ and $U+1$, the bin count and the least binary mask $V$ in the bin. In particular, among the 290 minimum-weight quotients at phase 1, 58 have difference weight 24 and 232 have difference weight 26. Both other phases give difference weight 26 at the minimum.

## Independent checks

For any fixed site, let $z$ count the remaining $V$ for which $(FV)_j=0$ and $t$ those giving any specified nonzero letter. These counts are site-independent by translation and equal for all three nonzero letters by multiplication by $S$ on the primitive component. Put $m=n-177$. Then $z+3t=m$. Also $V=J+FV+\overline{FV}$, so $V_j=1$ exactly when $(FV)_j$ is 0 or 1. By the [binary trace calculation](binary-unitary-census59.md#an-independent-check-on-the-total-weight), removing the three low-order rotation classes gives
\[
 z+t=268{,}455{,}611-(1+29+29)=268{,}455{,}552.
\]
Hence $z=134{,}247{,}960$ and $t=134{,}207{,}592$. If $a$ sites have $E_j=v$, the sum of the weights of $U$ is $59m-az-(59-a)t$. Here $a=1$ at phase 1 and $a=29$ otherwise. Adding 1 at site zero increases this sum by $z-t$ at phase 1 and leaves it unchanged for the other phases.

Each bin has size divisible by 29. A nonidentity square dilation fixing a lift would fix it under the entire square subgroup. A mask constant on its three orbits and of odd weight is one of $1,S,S^*$ or $J$. The first three belong to the excluded subgroup, and $J$ vanishes on both primitive factors. Taking the adjoint exchanges the last two phases and preserves both weights.

The [checker](one-alignment59.py) verifies the component products, both weights and Hermitian unitarity of a witness for every bin. It also checks the sums and symmetries above. Supplying the binary repeats both traversals at 11, 19 and 59. At the two small periods it compares the complete distributions and least representatives with a literal test over all binary masks.

~~~sh
python3 -IB one-alignment59.py one-alignment59.txt
D=$(mktemp -d)
c++ -O3 -mpopcnt -std=c++17 -Wall -Wextra -pedantic one-alignment59.cpp -o "$D/single"
python3 -IB one-alignment59.py one-alignment59.txt --binary "$D/single"
~~~
