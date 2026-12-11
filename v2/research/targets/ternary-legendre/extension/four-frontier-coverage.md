# Four edits at lengths 53 and 59

<!-- digest -->
**Any ternary Legendre pair at length 53 or 59 must have Hamming distance at least five.** The calculation excludes all 4,213 balanced four-change templates at 53 and all 5,264 at 59. These cover 292,825 and 455,126 labeled four-position supports, respectively. Existence at both lengths remains open.
<!-- /digest -->

## Exhaustion at length 53

A distance-four template specifies four cyclic positions and the ordered letter change at each. By [the balance and symmetry reduction](four-progressions.md#accounting-for-orientations-and-balance), both words have letter counts $17,18,18$ in some order. A template is balanced when the remaining 49 sites can be filled identically in the two words to give these counts. Their deficient letters can differ.

Common affine changes of index carry the pair equations to permuted lag equations. Common permutations of the three letters preserve the equations because each acts by rotation or rotation followed by conjugation, and the required correlation is real. Interchanging the words also preserves the equations. For each support orbit we identify only those site permutations coming from its affine stabilizer. The [coverage checker](four-frontier-coverage.py) can audit these reductions directly. It expands all $53\cdot52$ affine images of each of the 113 representatives, verifies disjointness and orbit sizes, and checks the total against $\binom{53}{4}$. On each representative it enumerates $6^4$ assignments of ordered unequal digits. Intersecting the possible common count vectors of the two rows leaves 450 assignments. Expanding the compact template list under literal letter permutations, row swaps and support stabilizers covers each of these exactly once up to its own stabilizer. Thus the 4,213 orbits cover 131,771,250 labeled balanced templates.

Each row of the following table counts newly excluded orbits. A template with evidence in several files contributes at its first exclusion.

| Test | Excluded at 53 | Remaining |
|---|---:|---:|
| Local residue degree | 1,905 | 2,308 |
| Global norm | 909 | 1,399 |
| Biquadratic projection | 9 | 1,390 |
| Additional factors | 169 | 1,221 |
| Individual places | 55 | 1,166 |
| Reciprocal square | 33 | 1,133 |
| Two-letter changes | 69 | 1,064 |
| Eight-slot progressions | 162 | 902 |
| Other direct parity joins | 373 | 529 |
| Additive modulo-four joins | 529 | 0 |

In the last row, every possible completion would give a [modulo-four join](four-frontier-mod4.md). The searches found none, even before checking balance or exact integer lags. Thus no assignment on the unchanged sites completes any remaining template. Combined with the [exclusion of zero through three changes](three-mixed.md), this proves the lower bound. It applies after any independent shifts, phase rotations or conjugate reversals and a common dilation, since each operation preserves the pair equations. It does not assert that five is attainable.

## Exhaustion at length 59

At length 59, all four changes within **twelve consecutive slots** of an arbitrary cyclic arithmetic progression are excluded. This covers 80 support orbits, 2,924 balanced templates and 249,806 of the 455,126 labeled four-site sets. The full census has 140 orbits of supports and 5,264 orbits of balanced templates. The same literal audit as at length 53 covers 450 balanced orientations per support, hence 204,806,700 labeled balanced templates. The common positions now number 55 and each word has counts $19,20,20$ in some order.

Before the final search, the tests excluded 4,744 templates, leaving 520 on 49 support orbits. At that point 287,448 labeled four-site sets were fully excluded. That checkpoint added 41 direct parity searches and 554 additive searches to the previous 1,115 open templates. The former checked 1,094,070,059 balanced parity joins without finding a pair. The latter found zero modular matches. Of these 595 searches, the 41 parity searches and 92 additive searches finish the supports with repeated directed differences. The remaining additive searches settle 331 Sidon templates through diameter 11 and 131 more at diameter 12. At diameters 12 through 17 the remaining counts were respectively 32, 217, 112, 93, 50 and 16.

Two disjoint search shards exhausted those 520 templates (261 and 259). The [receipt](four-frontier-mod4.json) gives 1,068 leaves for these templates. None of the leaves had a modulo-four match. A [single-site replay](four-frontier-mod4-59-replay.md) reproduced all nine counters on each of those leaves. Every completion satisfying the integer lag equations would give a match by the [additive identity](four-frontier-mod4.md). Together with the preceding 4,744 exclusions this covers all 5,264 templates, across all 140 support orbits. Combining the result with the [zero- through three-change exclusions](three-mixed.md) gives the distance bound at 59 under the same alignments as at 53.

All centrally symmetric supports are excluded at both lengths. A centrally symmetric four-site set is $b+\{u,-u,v,-v\}$ with $u,v$ distinct up to sign. Equivalently it is a nondegenerate cyclic parallelogram $\{a,a+s,a+t,a+s+t\}$. The center is unique, since two centers would compose to a nontrivial translation fixing a four-set in a prime-length cycle. Thus there are exactly $p\binom{(p-1)/2}{2}$ labeled such sets, giving 17,225 at length 53 and 23,954 at length 59. They constitute 13 and 14 affine orbits, respectively. All these supports fit inside the twelve-slot bound at length 59.

The exclusion of symmetric supports alone forces a surviving support at that stage of the search to have **trivial affine stabilizer**. A nonzero translation cannot preserve four sites in a prime-length cycle. Any other nonidentity affine symmetry has one fixed point, and all its other orbits have length $m>1$ dividing $p-1$. If the fixed point belongs to the support then $m$ divides three, impossible here since both primes are $2\bmod3$. Otherwise $m$ divides four. In that case a power of the symmetry acts by reflection about its fixed point, and the parallelogram exclusion applies.

## Counting supports with repeated differences

A four-site set is **Sidon** if its twelve ordered differences $a-b$, $a\ne b$, are all distinct. At length 53 the 36 affine support orbits violating this condition cover 80,613 labeled four-sets. The final 52 direct templates outside the ten-slot calculation gave 121,977,457 balanced parity joins and zero pairs at the original integer lags.

At length 59 the checker excludes all 40 non-Sidon support orbits, or 112,926 labeled four-sets. The 1,364 balanced template orbits on these supports include every orientation containing a three-term progression or a parallelogram. Thus any four-site support of a pair must have twelve distinct directed differences.

A repeated directed difference with four distinct endpoints makes the support a parallelogram, since $a-b=c-d$ gives $a+d=b+c$. With three distinct endpoints it gives a three-term arithmetic progression. Conversely, each such configuration repeats a directed difference. These two geometric classes account for the entire test.

The support count has a closed form at every prime $p\ge11$. There are $p(p-1)/2$ unordered three-term progressions, because their midpoint is unique. Normalize one to $0,1,2$. Adding a fourth point creates a second progression exactly for $-2,-1,1/2,3/2,3,4$. These are six distinct values and each produces exactly two progressions. Counting the incidences of a progression inside a four-set, and subtracting one overcount for each set with two, gives $p(p-1)(p-6)/2$ sets containing a three-term progression. A parallelogram through $0,1,2$ requires its fourth point to be $-1$ or $3$, so precisely $p(p-1)/2$ four-term progressions lie in both classes. Together with the parallelogram count above, this gives
$$
\#\{\text{non-Sidon four-sets}\}=\frac{p(p-1)(5p-31)}8,\qquad
\#\{\text{Sidon four-sets}\}=\frac{p(p-1)(p-9)(p-11)}{24}.
$$
The checker independently forms all twelve directed differences of each affine representative and weights each orbit by its size. Its length-59 counts also report how many templates remain on non-Sidon supports there.

## Replay

| Test | Evidence |
|---|---|
| Local residue degree and quadratic projections | [Global norm census](four-frontier-norm.md) |
| One common generator for three quadratic norms | [Biquadratic projection](four-frontier-quartic.md) |
| New divisors and completely factored residuals | [Factor supplement](four-frontier-factor.md) |
| Odd valuations at distinct primes with even total exponent | [Individual real primes](four-frontier-places.md) |
| Reciprocal square and eight-slot geometric searches | [Progression search](four-progressions.md) |
| Four changes exchanging the same two letters anywhere | [Common-letter search](four-frontier-shared.md) |
| Mixed templates with arbitrary support | [General finite join](four-frontier-join.md) |
| Additive modulo-four autocorrelation for fixed edits | [Modulo-four join](four-frontier-mod4.md) |

~~~sh
python3 -IB four-frontier-coverage.py --audit-orbits
python3 -IB four-frontier-coverage.py --p 59 --export /tmp/four-edit-59-open.json
~~~

The [batch worker](four-frontier-mod4.md#continuing-the-period-59-search) rebuilds the pending list from this coverage calculation and resumes saved subdivisions. For an individual open template the [checkpointed solver](four-frontier-worker.md) runs one process and records a replayable search tree. The [cofactor criterion](four-frontier-cyclic.md) proves that the field equation for the residual templates has a solution precisely when their integer spectral norm is an Eisenstein norm.

The first command checks the affine template universe and receipt structure, then counts the remaining orientations, support geometries, affine diameters and cases with complete norm factorization. The export gives the actual residual list. Neither command reruns the expensive searches. To verify the input claims, use the separate replays in the evidence table. A complete factorization only settles the arithmetic projection tests. A residual template is an unresolved possibility; constructing a pair requires a completion of its unchanged positions passing every integer correlation equation.
