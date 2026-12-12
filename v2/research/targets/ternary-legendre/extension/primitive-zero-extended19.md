# Two projective orbits at extended weight 19

For a period-59 ternary Legendre pair, align the rows so that their
difference over the four-element field vanishes at a primitive root.
Append the deficient letter of each row at infinity. In either of
the following cases the extended difference has weight 19.

* The rows differ at 18 finite sites and their deficient letters differ.
  The [physical completion](asymmetric59-weight18.md#the-rank-30-bound)
  now excludes this case.
* They differ at 19 finite sites and their deficient letters agree.

In both cases **the three missing-letter counts at the 19 changes
are 5, 5 and 9**. The extended rows have 13, 13 and 15 common copies
of the respective letters. In the first case all of these agreements
are finite. In the second case subtract one from the common count of
the deficient letter to get the finite counts. The case of 18 changes
with equal deficits has [extended weight 18](primitive-zero-extended18.md).

## A complete list from two seeds

Fix one primitive factor. Encode the finite coordinates by the masks
$a,b$ of the coefficients of $1,\omega$. The following seeds have
finite weight 18. Append their coordinate sums. In the table a class
is an affine orbit of the finite word under translations, multipliers
with conjugation at nonsquares, and nonzero scalars. The two numbers
in each column give the counts of classes of sizes 5,133 and 10,266.

| $a$ | $b$ | Delete a letter of count 5 | Delete a letter of count 9 | Delete zero | Extended words |
|---:|---:|---:|---:|---:|---:|
| 570469776 | 291543287095440 | 0, 5 | 1, 4 | 1, 20 | 307,980 |
| 8625606758 | 172289074599559214 | 0, 5 | 1, 4 | 1, 20 | 307,980 |

Use the [projective action](primitive-zero-extension59.md#coordinate-sums-in-the-extended-code)
on the 60 coordinates. For each finite puncture $t$, apply
$x\mapsto-1/(x-t)$, which sends $t$ to infinity. For the puncture
at infinity use the identity. Each map has determinant one. All other
projective maps taking the same coordinate to infinity differ by a
finite affine map. The [checker](primitive-zero-extended19.py) centers
each punctured support at its centroid, applies all 58 multipliers
and three scalars, and takes the least mask pair. Translation acts
freely, so the finite class size is 59 times the number of centered
images. The appended coordinate is determined by the finite word.
Thus adding the distinct class sizes counts the entire extended orbit.

The two lists have no common class. Together their finite images of
weight 18 account for $2(5133+9\cdot10266)=195{,}054$ words of nonzero
sum. Those of weight 19 account for $2(5133+20\cdot10266)=420{,}906$
words of zero sum. These are the full [puncturing counts](primitive-zero-extension59.md)
at this extended weight. The 62 classes also agree one by one with
the [radius-seven catalog](primitive-distance-audit.md). Both seeds
have the claimed profile and all transformations preserve it up to
permutation. Conjugation gives the result for the other primitive factor.

## The involution in each orbit

The projective group on the line, with conjugation as prescribed by
the determinant, and the three scalars have
$60\cdot59\cdot58\cdot3=615{,}960$ elements. Thus the stabilizer of
each extended word here has order two. Its involution acts nontrivially
on positions since a scalar alone cannot fix any nonzero letter.
The 19 nonzero positions and the 41 zero positions both have odd size,
so each set contains a fixed point. A nonidentity projective map has
at most two fixed points, hence there is exactly one of each kind.

Move those fixed points to zero and infinity. The map now acts as
$x\mapsto-x$. Since $-1$ is a nonsquare, this conjugates the alphabet
up to a scalar. It fixes one nonzero letter and swaps the other two.
The fixed letter must be the one occurring nine times. Consequently
the reciprocal class at finite weight 18 comes from deleting a letter
of count nine. At weight 19 the reciprocal class comes from deleting
the fixed zero. Any other puncture loses this involution, since an
affine stabilizer extends to a projective stabilizer fixing the
puncture.

## The orientations

The two extended rows each have 20 copies of each letter. Write
$n=(5,5,9)$ for the missing counts in cyclic order. Across the two rows
there are $19-n_i$ copies of letter $i$ at the changes. The common
entries contribute equally to both rows, so each has $(19-n_i)/2$
copies at the changes. This gives the stated common counts.

For a change missing letter $i$, call $i+1\to i+2$ positive and its
reverse negative, modulo three. Let $k_i$ count the negative changes
missing $i$. The first row has $n_{i-1}-k_{i-1}+k_{i-2}$ copies of
letter $i$ among the changes. Equating this to the second row's count
says that $2k_i-n_i$ has the same value $t$ for all three letters.
Thus $t=\pm1,\pm3,\pm5$. Exchanging rows reverses the sign. There are
\[
  \sum_{t=1,3,5}
     \binom5{(5+t)/2}^2\binom9{(9+t)/2}
   =12{,}600+2{,}100+36=14{,}736
\]
orientations up to exchange. At finite weight 18 each orientation
specifies the ordered deficits via the change at infinity. At weight
19 one still chooses the common deficient letter. These counts precede
the tests for physical completions.

## Reproduction

~~~sh
set -eu
D=$(mktemp -d)
c++ -O3 -std=c++17 -mpopcnt primitive-distance-audit.cpp -o "$D/catalog"
"$D/catalog" --orbit59 > "$D/c59"
python3 -IB primitive-zero-extended19.py --catalog "$D/c59"
~~~
