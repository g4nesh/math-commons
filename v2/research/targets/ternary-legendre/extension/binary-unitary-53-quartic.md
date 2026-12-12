# A weight-13 Hermitian unit at period 53

Let \(H\) be the subgroup of nonzero fourth powers modulo 53. Then
\[
 H=\{1,10,13,15,16,24,28,36,42,44,46,47,49\},
 \qquad U(Z)=\sum_{h\in H} Z^h .
\]
In \(\mathbb F_4[Z]/(Z^{53}-1)\) this polynomial satisfies \(UU^\dagger=1\). Together with the [computed exclusions through weight 11](binary-unitary-audit.md), it gives **13 as the minimum weight of a nonmonomial Hermitian unit at period 53**. Any unit has odd weight because each occupied site contributes 1 to the constant coefficient of the product.

All coefficients of \(U\) are in \(\mathbb F_2\), so conjugation fixes them. At a shift \(d\) the product coefficient is the parity of \(|H\cap(H+d)|\). This size is constant under \(d\mapsto hd\) for \(h\in H\). The disjoint cosets represented by 1, 2, 4, and 8 exhaust the nonzero shifts. The four intersections can be checked directly from the displayed set.

| \(d\) | \(H\cap(H+d)\) |
|---:|---|
| 1 | 16, 47 |
| 2 | 15, 44, 46, 49 |
| 4 | 28, 46 |
| 8 | 1, 24, 36, 44 |

The quadratic residues are the cosets represented by 1 and 4, with intersection size 2. The other two cosets have size 4 intersections. In fact the counts at opposite shifts agree, and negation interchanges the two cosets in each quadratic class, so the first two rows already suffice. Every nonzero coefficient vanishes, and the constant coefficient is \(13\bmod2=1\). This proves the upper bound directly. A Legendre pair at 53 would need a unitary quotient satisfying additional composition and integer correlation equations. Existence of such a pair remains open.

## Classification when the fifth power is a monomial

Let \(M=\{\lambda Z^a:\lambda\in\mathbb F_4^\times,\ a\in\mathbb Z/53\}\). If a Hermitian unit \(Q\) satisfies \(Q^5\in M\), then either \(Q\in M\) or its coefficients, up to a shift and common phase, are the indicator of one of the four cosets of \(H\). In particular this condition specifies **636 distinct nonmonomial quotients**, and every one has weight 13. All powers and products in this statement are cyclic convolutions.

Indeed, raising to the fifth power permutes the 159 elements of \(M\). Divide \(Q\) by the unique monomial whose fifth power is \(Q^5\), leaving a Hermitian unit \(V\) with \(V^5=1\). Its principal value is 1, as the other two nonzero scalars have order three. The two primitive factors over \(\mathbb F_4\) have degree 26. The [Hermitian involution exchanges them](even-windings53.md#consequences-over-the-four-element-field), so unitarity determines the second value once the first is specified. In the first field the polynomial \(T^5-1\) has at most five roots. This gives at most five normalized units.

To exhibit all five, characteristic-two squaring sends an indicator of a set \(S\) to the indicator of \(2S\). Since \(-1/4=13\pmod{53}\) belongs to \(H\), we have \(4H=-H\) and \(U^4=U^\dagger\). Thus \(U^5=1\). The four indicators \(U,U^2,U^4,U^8\) have disjoint nonempty supports \(H,2H,4H,8H\), and the identity is different from all four. This exhausts the five possibilities. Undoing the unique monomial normalization gives \(4\cdot159=636\) nonmonomials. Other weight-13 units can have different orders modulo \(M\).

For a proposed period-53 first row \(X\), each such normalized quotient determines a unique candidate second row in the four-element field. For a coset \(S\), form the three binary cyclic convolutions of its indicator with the color masks of \(X\). At each site an odd number of the three results are 1, since \(|S|=13\). Three ones sum to a zero letter over \(\mathbb F_4\); one gives its corresponding color. Thus disjointness of any two output masks already tests whether every output letter is nonzero. A surviving word still needs the prescribed composition and all directed integer correlation checks. The [order-four mask completion](binary-unitary-quartic-completion53.md) excludes this quotient family whenever either deficient color class is invariant under an affine map of order four. For other masks, the [cubic congruences](binary-unitary-mask-weights.md) give necessary conditions on the input colors.

The [within-row calculation](color-ratio53.md#complete-join-for-the-majority-masks) also excludes the four normalized nonidentity fifth roots as ratios of two majority masks in either row. That calculation concerns two masks in a single word. The quotient of two entire words is a separate question.

## Search receipt

[Cut 5](binary-unitary-53-13-cut5.txt) of the [enumerator](binary-unitary-filter.cpp) visited 868,237,545 centered anchored supports and returned three support representatives with all coefficients equal to 1. Their multiplicative stabilizer orders are 1, 13, and 1. The three orbits give \(3\cdot 53\cdot 52(1+1/13+1)=17{,}172\) labeled units, including translations, dilations, and nonzero scalar multiples. This count covers cut 5. The minimum-weight claim needs only the displayed subgroup and the completed lower-weight exclusions.

To replay the archived small controls, lower weights, and all three cut-5 witnesses from this directory, use a fresh destination.

~~~sh
D=$(mktemp -d)
python3 -IB search-checkpoint.py restore "$D"
cp binary-unitary-53-13-cut5.txt "$D/unit-filters/53-13-5.txt"
python3 -IB binary-unitary-audit.py "$D/unit-filters"
~~~
