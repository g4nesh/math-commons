# Reflection across the rows at a primitive-zero alignment, period 59

**If any exceptional alignment exists, no reflection carries an entire
color class of the first row to any color class of the second.** This
applies to every phase and every reflection center. A reflected color match would
therefore force zero such alignments. Existence of unrestricted pairs
remains open.

## The remaining six quotients

Use the [alignment convention](primitive-zero-alignments59.md). An
exceptional alignment is a phase and shift of the two words such that
their difference vanishes at a primitive factor over the four-element
field. Both rows are [units](singular59-census.md). The
[orientation argument](color-norms59.md#the-orientation-of-the-matching-map)
shows that a reflected match between any two colors, together with even
one exceptional alignment, forces **two alignments with equal shifts**.
Only six normalized [quotients](primitive-zero-quotients59.md#coefficient-profiles)
remain in that case.

Write $A$ for the binary mask of the nonzero quadratic residues and $J$
for the all-ones mask. Up to a phase and a shift of the second row, and a
common dilation interchanging the residue and nonresidue sets if necessary,
the six cases take the form
\[
       Y=(A+sJ)X,\qquad s\in\{0,\omega,\omega^2\}.
\]
In fact the sparse operators are scalar multiples of the two residue
masks and the dense ones differ from them by constant vectors. Both residue
masks have odd weight 29. The value $s=1$ would give zero augmentation.
Here $A^2=A^*$ and $AA^*=1$ in the binary ring. In this normalization
a reflected match has to be between **identical** labels. Indeed the
primitive multiplier is binary, so the first matching rule has parameter
one, and the second rule alone cannot give a reflection.

Translate both rows to put the reflection center at zero and rotate both
alphabets to make the matched letter 1. Write $E,F$ for the masks of
$1,\omega$ in $X$. For $s=0$, the deficient colors coincide. When $E$
is a majority color, take $\omega$ deficient by simultaneous conjugation.
For $s\ne0$ the ratio of deficient letters is $1+s\ne1$. A whole matched
color must then have majority size 20 in both rows. Simultaneous conjugation
lets us take $\omega$ deficient in $X$ and $\omega^2$ in $Y$, so $s=\omega^2$
and $sJX=J$. The three remaining cases have masks in $Y$ given by
\[
       E^*=AE,\qquad G=AF+tJ,\qquad
       (|E|,t)\in\{(19,0),(20,0),(20,1)\}.
\]
Here $G$ marks $\omega$. In the dense case adding the field element 1 at
each site toggles the two binary mask components for $\omega,\omega^2$.
This follows directly from the indicator formula
$J+\lambda^{-1}X+\lambda\overline X$ applied to each letter. Thus
$|F|=39-|E|$ and $|G|=|F|+t$.

## Counting the matched masks

Put $K(H)=H+(AH)^*$. This symmetric matrix squares to zero. Its column
at $i$ is $Z^i+(Z^i A)^*$. Multiplication of site indices by 4 commutes
with $K$ and cycles the 29 nonsquares, in the order $2\cdot4^j$.
The columns at these sites are independent by binary elimination.
Consequently they span the full even part of $\ker K$ and the odd part
consists of its complements. The coefficient choice on these 29 columns
is a binary string, and multiplication by 4 rotates the string.

There are $2+(2^{29}-2)/29=18{,}512{,}792$ rotation orbits. Any marked
mask fixed under a nonidentity square multiplier has cardinality 0 or 1
modulo 29 by its cycles. Both required sizes therefore give free orbits.
The [inventory enumerator](aligned59-inventory.cpp) generates necklaces
by prefix repetition and extension. It independently traverses all
$2^{29}$ even masks and their complements with a second choice of basis.
The [checker](aligned59-inventory.py) tests strict minimality under rotations,
reconstructs each mask and verifies the full weight counts including
the MacWilliams transform. The distinct minimal representatives times
29 exhaust their respective weight totals.

| Matched size | All fixed masks | Representatives |
|---:|---:|---:|
| 19 | 1,677,592 | 57,848 |
| 20 | 6,879,264 | 237,216 |

The [inventory](aligned59-inventory.json) includes the analogous enumeration
at period 11, where the nonsquare cycle has length 5. Direct enumeration
of all subsets there gives the same three orbits.

## Recovering both principal cases together

Outside the matched mask, let $C$ be the agreements with the conjugate
reversal of $Y$ and $S$ the disagreements. Now
\[
      C=F+G^*=KF+tJ,\qquad S=J+E+C .
\]
Thus $C$ is fixed and $|C|\bmod2=t$. Empty $C$ or $S$ would give
[affine copies](affine59-search.md). The [solver](aligned59.cpp) restricts
$F$ to the complement of $E$ and eliminates the forbidden coordinates
of $AF+tJ$ on $E^*$. At $|E|=20$ it includes $t$ as an extra binary
variable. It then projects this solution space to $C$. For each nonempty
proper block in the image, use a linear preimage and a basis for the kernel
of this projection. Every kernel element has $t=0$ by parity.

The integer skew condition for $W=2(F\cap C)-C$ is $WE^*=EW^*$.
As in the [quadratic reduction](mirror-colors.md#the-skew-residual-is-quadratic),
its residue modulo four is linear on the kernel for fixed $C$, with
quadratic dependence on the projected coordinates. This reduction uses
the fixedness of $C$ and $E$, which holds for both values of $t$.
Each solution is checked directly for its mask equations, skew residue,
both color counts, exact skew and the integer pair equations in that order.

The [results](aligned59-results.json) count projected nonempty proper
blocks, soluble systems, lifts and the subsequent checks.

| Size | $t$ | Blocks | Soluble | Lifts | Balanced | Exact skew | Pairs |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 19 | 0 | 118,357,018 | 121 | 496 | 56 | 0 | 0 |
| 20 | 0 | 121,326,944 | 218 | 896 | 56 | 0 | 0 |
| 20 | 1 | 121,326,944 | 232 | 944 | 62 | 4 | 0 |

The four balanced exact-skew lifts come from two matched masks. The
[terminal check](aligned59-finalists.py) recovers both lifts for each
mask by direct row elimination. All four have lag-one transition counts
$(38,40,40)$ but lag-two counts $(34,42,42)$. This finishes the six
remaining operators and proves the reflection exclusion.

## Verification

The [driver](aligned59.py) recomputes the dimensions and number of blocks
for every mask. Let $B=E^c$. The dimension of the kernel of the projection
is $|B|-\operatorname{rank}K_B$, with site subscripts selecting columns.
At $t=0$ the projected dimension is
$\operatorname{rank}K_B-\operatorname{rank}A_{E^*,B}$. The $t=1$ case,
when allowed, has an equally large projected coset exactly when the
all-ones vector on $E^*$ lies in the restricted column span. The driver
subtracts $C=0$ and tests $C=B$ by solving $K_B F=B+tJ$. It checks every
reported lift and compares all stages with direct subset choices at 11.

The [separate check](aligned59-audit.py) reconstructs the simultaneous
site equations at each saved nonempty sample. It enumerates the fixed blocks
of the required parity, then solves $KF=C+tJ$ and the individual skew
equations without the projection or quadratic table. The first two commands
use just the committed files. The remaining commands replay both searches
with resumable blocks of 1,024 marked masks.

~~~sh
python3 -IB aligned59-audit.py aligned59-results.json
python3 -IB aligned59-finalists.py aligned59-results.json
D=$(mktemp -d)
c++ -std=c++17 -O3 -mpopcnt aligned59-inventory.cpp -o "$D/list"
c++ -std=c++17 -O3 -mpopcnt aligned59.cpp -o "$D/solve"
"$D/list" 11 > "$D/small"
"$D/list" 59 > "$D/target"
python3 -IB aligned59-inventory.py "$D/small" "$D/target" --compare aligned59-inventory.json
python3 -IB aligned59.py "$D/work" "$D/small" "$D/target" --binary "$D/solve" --compare aligned59-results.json
~~~
