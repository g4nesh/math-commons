# Five changes in a short arithmetic progression

At lengths 53 and 59, suppose the words of a ternary Legendre pair differ at
exactly five sites after an alignment preserving the pair equations.
**The five sites cannot fit in seven consecutive slots of a cyclic
arithmetic progression with any nonzero step.** The
[shared-color calculation](common-color-five.md) also excludes five
changes involving just two letters on arbitrary supports. The case
of five mixed changes beyond the bound here remains open.

## Coverage

The affine diameter is the minimum of the largest coordinate over
all common affinely transformed supports with least coordinate zero.
The table groups the supports by their *minimum* diameter. Here each
class allows every translation and every nonzero dilation. Each
template specifies a support and the ordered change at each of its
five sites. The last two columns count full assignments that satisfy
the additive congruence before composition or exact correlation checks.

| Diameter | Classes | Labeled supports at 53 | At 59 | Templates per period | Mixed per period | Modular matches at 53 | At 59 |
|---:|---:|---:|---:|---:|---:|---:|---:|
| [4](five-progressions-4.json) | 1 | 1,378 | 1,711 | 109 | 103 | 0 | 0 |
| [5](five-progressions-5.json) | 2 | 5,512 | 6,844 | 410 | 390 | 0 | 0 |
| [6](five-progressions-6.json) | 6 | 13,780 | 17,110 | 1,038 | 986 | 0 | 0 |

## Checking the symmetry reduction

Use the [six arrows and deficient-letter convention](four-progressions.md#accounting-for-orientations-and-balance).
Each arrow has an exponent $e$ modulo six and gives
$(X_i-Y_i)/(1-\omega)=(-\omega)^e$. Choose the deficient letter of
the first word, subtract its five prescribed digits and add those of
the second word. Require counts $(h-1,h,h)$ up to permutation in both
words, where $p=3h-1$.

To obtain supports of diameter $d$, use the endpoints $0,d$ and any
three interior sites. For every nonzero dilation translate each of
the five sites to zero in turn. Take the least maximum coordinate,
breaking ties lexicographically. For that representative, find its
affine stabilizer by trying the images of its first two sites.
Combine these actions with $e\mapsto \pm e+c$ on all the arrows, from
exchanging words and applying the same letter permutation to both.
Thus the first exponent can be set to zero. Keep the least exponent
tuple in each orbit.

The separate [coverage audit](five-progressions-audit.py) enumerates
all five-subsets of successive intervals and normalizes every ordered
pair of their sites to $0,1$. It checks the first diameter of each
class and counts its images by the stabilizer order. It tries all
$6^5$ ordered assignments directly. The difference of the two
histograms must be zero or a permutation of $(-1,0,1)$, sufficient
for composition because $h-1>5$. This leaves 2,400 assignments per
support. The audit expands each saved template by affine symmetries,
all six common letter permutations and both word orders. These
orbits must be disjoint and cover exactly that list.

## Testing the free digits

Use the [additive modulo-four equation](four-frontier-mod4.md#linearizing-the-original-equations)
in the full cyclic ring. For each template put
$\Delta=X-Y$, $T=\Delta\Delta^\dagger$, $A=Y\Delta^\dagger$ and
$P=2(p+1)-2J$, where $J$ has every coefficient one. Necessarily
\[
 T(A^\dagger-A)+2A^2=PT-T^2 \pmod 4.
\]
Subtract contributions of the five fixed digits of $Y$ and choose
one of the three columns at each remaining site. The left partition
takes the free sites whose doubled cyclic distance from the midpoint
of the endpoints is at most $\lfloor p/2\rfloor$. On either side
each prefix is tested against the subgroup spanned by all remaining
columns. Every candidate with matching hashes is checked on the full
residues. An exact pair stops the search for direct verification.

The [driver](five-progressions.py) builds two searches in a temporary
directory. It checks the pinned source of the four-edit solver,
changes its array sizes, position parsing and loop limits to five,
and omits the separate norm sieve. It uses the original single-site
and block modulo-four implementations unchanged. Both must agree on
all counters. The controls independently form the integer correlation
errors for every filling with changes on five consecutive sites at
periods 5 and 11 and one further template with sites $0,1,2,3,5$
at 11. Across 118 templates the five modular matches are all actual
pairs, including the example on the support with a gap.

## Replaying the receipts

Each case lists the arrow string, left mask, binary logarithm of the
free column span size, visited nodes on each side, retained leaves on
each side, full modular matches, balanced matches and exact pairs.
The first loop checks the receipt structure and source digests. The
audit checks the support and arrow coverage independently. The last
loop repeats the digit searches with a C++17 compiler supporting
unsigned 128-bit integers. Reuse the same work directory and executables
to resume at the first unfinished template.

~~~sh
set -eu
for d in 4 5 6
do
    python3 -IB five-progressions.py "$d" --compare "five-progressions-$d.json"
done
python3 -IB five-progressions-audit.py 6
D=$(mktemp -d)
for d in 4 5 6
do
    python3 -IB five-progressions.py "$d" --work "$D" --controls \
        --compare "five-progressions-$d.json"
done
~~~
