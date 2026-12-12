# Can a nonzero lag have 15 or 23 agreements?

In the [rank-30 case at 59](character-winding59.md), consider a
putative deviation of four from 19. On the scale
$a_s=(M_s-19)/2$ this means an entry of magnitude two. Normalize
one such entry to $a_1=2$ by exchanging the rows and dilating.
The character winding can again be given the positive sign by
conjugating the letters.

**Neither 15 nor 23 can occur.** Thus the only possible counts at
nonzero lags are 17, 19 and 21. This is conditional on rank 30.

## Enumerating signed multisets

The [frequency sign bound](character-signs59.md) gives $Q\le16$.
Place multisets $U,V$ on sites 2 through 29, with disjoint supports
and multiplicities at most two. The vector on these sites is their
difference. If $|U|=t$ then $|V|=t+2$ since the entries sum to zero.
The square sum is at least $4+t+(t+2)$, so $0\le t\le5$.
Group each list by mass and sum of squared multiplicities and
use only groups whose square sums together are at most 12.

The [scan](character-double59.cpp) considers **33,408,702,460**
disjoint choices. These are placements after normalization. They
need not all be distinct under dilation and row exchange. The
[checker](character-double59.py) counts the choices independently
by assigning one signed multiplicity per site.

As in the [large-deviation test](character-winding59.md), use the
[certified cosine table](one-split-spectrum.py). Put $S=2^{36}$,
$g=8$ and $\epsilon_k=1$ for $1\le k\le14$, $-1$ otherwise
through $k=29$. For each frequency $k$ round
$2g\epsilon_k\cos(2\pi kj/59)$ to $w_{kj}$, verifying the
rounding with the table error included. The upper bound 6.7 on
the absolute spectrum implies
\[
 \sum_{j\in U}w_{kj}
 \ \le\
 \lfloor6.7g+t+2\rfloor-2w_{k1}+\sum_{j\in V}w_{kj}.
\]
Indeed there are $2t+4$ occurrences including site 1, with at
most half a unit of error per occurrence.

For each $V$, intersect the bit sets of all $U$ meeting these
thresholds and remove those sharing a site with $V$. The **234,367**
placements that pass are tested on the full $S$ grid, requiring
absolute values at most $\lfloor6.7S\rfloor+14$. The 14 covers
the table error on all occurrences. We also require an odd entry
by the [identity exclusion](unit-spectrum59.md).

## Exact comparisons and arithmetic

Of **678** survivors, 113 have support at most four, already
[excluded separately](character-sparse59.md). Each other survivor
has only one entry of magnitude two. Replacing 6.7 by the exact
bound $20-\sqrt{177}$ excludes 16 more by strict comparisons on
the enclosed values. This leaves 549 placements. Their square
sums are 8 in 427 cases, 10 in 119 and 12 in three.

For a remaining vector either sign must be attainable by one row.
For its recorded sign $\delta$ compute the required absolute norm
\[
 n=\prod_{k=1}^{29}\big((20+\delta A(\zeta^k))^2-177\big)
\]
by the [same CRT method](character-four59.md#replaying-each-exclusion)
as for four sites. Check the result against the Newton identities
for a control of each sign. The record supplies a coprime divisor
or split factors for the [two relative norms](character-winding59.md#keeping-the-same-prime-choices-in-two-fields).

| First arithmetic obstruction | Placements |
|---|---:|
| Coprime divisor | 443 |
| Eisenstein residue at 59 | 66 |
| Further residue at 3 | 21 |
| Imaginary quadratic lattice | 19 |

## Replay

The [data](character-double59.json) list the mass and square sum
of $U$ then $V$, the two list lengths, the disjoint count and
the two pass counts for each group. The remaining fields give
a certificate per excluded placement after the spectral tests,
counts by reason and the uncovered list. As a control, restrict
to sites 1 through 11 and use the bound 12. Direct enumeration
and the bit sets agree on all 49,495 survivors of 88,915 placements.
Use Python 3.12 with `python-flint==0.9.0`.

~~~sh
set -eu
D=$(mktemp -d)
c++ -O3 -std=c++17 character-double59.cpp -o "$D/check"
python3 -IB character-double59.py "$D/check" --control
~~~
