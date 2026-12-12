# Affine matches of one color for minimum-weight quotients at 53

Suppose a period-53 ternary Legendre pair has a quotient of weight 13. Remove its global phase and translation from the second row. If the positions of a color in the first row and of its corresponding color in the second row are affinely equivalent, **the matching map must be a reflection**. This holds for the deficient color and for either corresponding majority color. The [full reflection search](mirror-colors.md#period-53) now excludes that last multiplier. Thus no affine map can match corresponding colors.

## From the quotient to a binary mask equation

By the [minimum-weight census](binary-unitary-53-census.md), a common dilation puts the quotient in one of seven binary forms \(U\). Each has odd weight and satisfies \(UU^*=1\), with star denoting reversal. At every site, applying \(U\) to the three input color masks sets an odd number of output bits. Setting all three would give the zero field letter. A physical word therefore has just one output bit, in the corresponding color. Write \(A\) and \(B=UA\) for the two masks under discussion. Both have size 17 or both have size 18. The principal value \(U(1)=1\) identifies the deficient letters of the two normalized rows.

For a match \(B=sA+t\) in site coordinates, first suppose \(s=1\). The binary primitive cyclotomic factor at 53 is irreducible, and a nonempty proper mask is nonzero there. Cancelling \(A\) at that factor in \((U-Z^t)A=0\), and using \(U(1)=1\), gives \(U=Z^t\), contradicting weight 13. For \(s\ne 1\), translate the two rows together to move the unique fixed point \(t/(1-s)\) to zero. This leaves \(U\) unchanged. With \(D_s\) denoting multiplication of site indices by \(s\), the remaining equation is
\[
                    UA=D_s A .
\]
The search ranges over all 50 multipliers other than 1 and \(-1\). It keeps each support and multiplier separately.

## Enumerating the matched color

In the binary cyclic ring, the column at site \(j\) of \(U-D_s\) is \(Z^jU+Z^{sj}\). The [mask enumerator](binary-unitary-affine-color53.py) computes a kernel basis and enumerates all words of the two desired weights. An [independent field calculation](binary-unitary-affine-color53-field.py) treats \(s=2^e\bmod 53\) as Frobenius in \(\mathbb F_{2^{52}}\). There the nonzero components satisfy \(x^{2^e-1}=u\), where \(u\) is the image of \(U\). A discrete logarithm decides solvability. In the soluble case the full solution space in that factor is a scalar multiple of \(\mathbb F_{2^{\gcd(e,52)}}\). Each primitive component has two lifts to a cyclic mask. Both calculations give the same 1,672 sorted records \((U,s,A,B)\).

| Order of multiplier | Systems | 17-site masks | 18-site masks |
|---:|---:|---:|---:|
| 4 | 14 | 1,644 | 0 |
| 13 | 84 | 2 | 14 |
| 26 | 84 | 2 | 4 |
| 52 | 168 | 6 | 0 |

There is a direct explanation for the two zero entries in the majority column. Since \(BB^*=AA^*\) in the binary ring, the parity of \(n_d=|A\cap(A+d)|\) is constant on each multiplicative \(s\)-orbit of nonzero differences modulo sign. At orders 4 and 52 these orbits have even sizes 2 and 26. Thus the sum of \(n_d\) over one representative of each sign class is even. It counts the \(\binom{|A|}{2}\) unordered pairs of sites. For \(|A|=18\) this count is 153. The parity obstruction holds for every binary unitary quotient at 53.

### Difference parities at multiplier orders 13, 26 and 52

For any binary unitary quotient, multipliers of order 13 or 26 generate,
together with negation, the subgroup of nonzero squares. Write $Q,N$ for
the indicators of the squares and nonsquares. Each is a single orbit of 13
differences modulo sign. The sum of their two parities equals
$\binom{|A|}{2}\bmod2$. A 17-site mask therefore has equal parities.
If both were odd then $AA^*=J$, the all-ones mask. This is impossible
at the primitive field factor, where $J$ vanishes and both $A$ and $A^*$
are nonzero. Thus $AA^*=1$. An 18-site mask has opposite parities and
$AA^*$ equals $Q$ or $N$. At order 52 the two orbits merge. The same
argument forces $AA^*=1$ for a 17-site mask and excludes size 18.

Order 13 also restricts the quotient. For $s=2^e$ of that order,
$\gcd(e,52)=4$. The primitive component $u=x^{2^e-1}$ is a fifth power,
and $2^{52}-1$ contains just one factor of 5. Thus the order of $u$ is
prime to 5. Conversely the exponent map has image of index
$\gcd(2^e-1,2^{52}-1)=15$, and the binary norm-one group has order
$2^{26}+1$, coprime to 3. Within this group an element of order prime to 5
therefore admits a nonzero primitive solution $x$. At weight 13 the
[orders modulo monomials](binary-unitary-53-census.md#orders-modulo-monomials)
exclude 33,708 of the 50,244 labeled quotients from an order-13 match
before any mask-weight or color-completion test. The shift group has order
53, so it preserves the condition on the factor 5.

A [direct difference count](binary-unitary-affine-norm53.py) on all 28 mask
cases at these three orders gives 10 with $AA^*=1$, eight with $AA^*=Q$
and ten with $AA^*=N$. It also checks three planted nonmonomial quotients
at the prescribed mask weights, one for each norm. Replay with
`python3 -IB binary-unitary-affine-norm53.py`.

## Completing the other colors

Choose a second input mask \(F\) disjoint from \(A\), and require \(G=UF\) disjoint from \(B\). These are binary linear constraints on the sites outside \(A\). The third input and output masks are then the respective complements, since \(U\) fixes the all-ones mask. If \(|A|=17\), assign size 18 to \(F,G\). If \(|A|=18\), use the deficient color for \(F,G\) and assign it size 17. In each ordering the third class has size 18. A common renaming of the three letters preserves the required difference counts.

The [completion program](binary-unitary-affine-color53.cpp) enumerates each resulting kernel. It tests integer color differences in both words in the original coordinates. A nonzero lag must have 34 equal, 36 forward and 36 backward differences. The counts below include the support and multiplier of each mask case.

| Test | Surviving assignments |
|---|---:|
| Physical in both rows | 1,739,063,296 |
| First row balanced | 229,672,400 |
| Both rows balanced | 121,330,256 |
| Lag 1 | 11,297,846 |
| Through lag 2 | 1,042,014 |
| Through lag 3 | 99,238 |
| Through lag 4 | 9,338 |
| Through lag 5 | 840 |
| Through lag 6 | 72 |
| Through lag 7 | 4 |
| Through lag 8 | 0 |

A [separate subset join](binary-unitary-affine-color53-control.py) recovered all four survivors through lag seven. Each has the quartic-residue quotient and multiplier 23 or 30. Literal digit comparisons at lag eight give \( (32,40,34) \) or \( (32,34,40) \). The four form one orbit under exchanging majority colors and simultaneously reversing and exchanging the rows. The same control separately recovered all five lag-four survivors in an 18-site case and checked their failures at lag five.

## Replay

The [portable receipt](binary-unitary-affine-color53-results.json.gz) contains one record per sorted mask case. Its SHA-256 is `b1276318021b8cf6e319719f042c32bb6b094fc9a2d708d4f35854621d789c15`. Verify the inventory and receipt from this directory with
~~~sh
python3 -IB binary-unitary-affine-color53-field.py
python3 -IB binary-unitary-affine-color53-control.py
python3 -IB binary-unitary-affine-color53.py verify binary-unitary-affine-color53-results.json.gz
~~~

For an independent run of the completion, choose a work directory and run
~~~sh
mkdir -p "$R"
c++ -O3 -std=c++17 binary-unitary-affine-color53.cpp -o "$R/affine-color53"
python3 -IB binary-unitary-affine-color53.py control "$R/affine-color53"
python3 -IB binary-unitary-affine-color53.py run "$R/affine-color53" "$R/cases" "$R/affine-color53-results.json.gz"
cmp "$R/affine-color53-results.json.gz" binary-unitary-affine-color53-results.json.gz
~~~

Each case is saved atomically. With the same binary, a restart rechecks existing cases and continues at the first missing one. The controller saves any exact witness and checks it against literal digit differences before pausing.
