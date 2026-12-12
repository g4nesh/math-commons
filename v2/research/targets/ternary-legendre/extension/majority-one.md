# Majority masks differing from translates by one replacement

At period 53 or 59 let $E,F$ be the two majority masks in **one row** of a
ternary Legendre pair. For every shift $t$,
\[
   |F\mathbin{\triangle}(E+t)|\ge 4 .
\]
This needs no restriction on the mate or on the quotient. In fact the
same bound holds for any word with counts $(h-1,h,h)$ satisfying the
individual power ceiling at either period, where $h=(p+1)/3$. The [odd-order bound](majority-translation.md)
rules out equality of the masks. The calculation here excludes a
symmetric difference of two. The comparison is within one word, so it
does not imply a distance bound between words.

## Normalization and counting

Write $p=3h-1$ with $p$ prime. Shift zero gives difference $2h$.
For a nonzero shift, dilate the sites to make $t=1$, then translate
to put the unique deleted site at zero. These permutations preserve
the power ceiling. Now
\[
  F=((E+1)\setminus\{0\})\cup\{v\},\qquad 1\le v<p .
\]
In particular $p-1\in E$. Disjointness says that the other $h-1$
positions of $E$ form an independent set on the path $0,\ldots,p-3$,
since $p-2$ would conflict with $p-1$. Conversely any such set works
if $v$ is outside $E$, $E+1$ and $\{0\}$. There are $h-1+[0\in E]$
such sites. These choices retain the ordered masks and the designated
shift. A word may have several designated shifts.

Subtract $0,1,\ldots,h-2$ from the ordered free positions. The resulting
strictly increasing list gives the following counts of masks and
mask-site pairs.
\[
 M=\binom{p-h}{h-1},\qquad
 T=(h-1)M+\binom{p-h-1}{h-2}.
\]
The last binomial counts the lists starting at zero.

The [enumerator](majority-one.cpp) splits the path into lengths $L,R$
with $L=\lfloor(p-2)/2\rfloor$. Fix the size $a$ on the left and the
occupancy $d$ of the last left site. Omit the first right site when
$d=1$. With $b=h-1-a$ this gives two independent lists of lengths
\[
   \binom{L-a}{a-d},\qquad \binom{R-d-b+1}{b}.
\]
The [driver](majority-one.py) splits the first list into consecutive
blocks. The subsets starting at zero come first in lexicographic
order. It checks the list lengths and both counts for each block,
then checks the two totals $M,T$.

## Testing all replacements at once

Put $c=1+\omega=e^{i\pi/3}$ and $z=e^{2\pi i k/p}$. At $k\ne0$ the
Fourier transform of the word divided by $\omega-1$ is
\[
  B_k+c z^v,\qquad
  B_k=z^{p-1}+\sum_{j\in E\setminus\{p-1\}} (z^j+c z^{j+1}).
\]
The power condition is $|B_k+c z^v|^2\le2h$. Each list entry stores
its contribution to $B_k$, with $p-1$ on the right. The first test
uses frequencies $k=(p+1)/2,\ldots,p-1$. At each frequency and each
square of a grid, a precomputed bit mask gives all $v$ for which the
translated square can meet the power disk. Intersecting these masks
with the admissible sites checks every replacement. The second test
recomputes the surviving sums without the grid and uses **all**
nonprincipal frequencies.

### Integer bounds

For $A=2^{45}$ the [cosine brackets](conjugate.py) certify integers
$C,S$ approximating $2A\cos\theta,2A\sqrt3\sin\theta$ within $1/2$.
Put $a_0=\lfloor\sqrt3 A\rfloor$. The coordinates of $e^{i\theta}$
and $ce^{i\theta}$ are approximated by
\[
 \left(\frac{C}{2A},\frac{S}{2a_0}\right),\qquad
 \left(\frac{C-S}{4A},\frac{3C+S}{4a_0}\right).
\]
Each error is at most $3/A$ by the input errors and
$0\le\sqrt3 A-a_0<1$. Rounding to multiples of $1/Q$ with
$Q=2^{20}$ or $2^{38}$ therefore costs less than $1/Q$ in total
per coordinate of each unit term. There are $2h$ such terms,
including the replacement.

The grid uses $Q=2^{20}$. Truncating each partial sum toward zero
to a multiple of $1/256$ costs less than $1/256$ per coordinate per
half. The 32 bins in either direction have width $1/2$ and cover
$[-8,8)$. A coordinate outside this range already forces a magnitude
of at least $8-1-2/256-2h/Q>\sqrt{2h}$ for $h\le20$. Otherwise translate
the bin by the rounded replacement coordinate and enlarge both ends
by $2/256+2h/Q$. The second test uses the untruncated sum with
radius $2h/Q$. In both tests the squared distance of the box from
the origin is a lower bound. Reject only if that bound strictly
exceeds $2h$. The integer sums are at most $40Q$ in absolute value
and the squared distances fit signed 64-bit integers at $Q=2^{20}$.
The driver uses Python integers at the finer scale on any remaining
rows, summing $E$ and $F$ directly.

## Results

| Period | Masks | Replacements tested | Through grid | Through second test | Through finer test |
|---:|---:|---:|---:|---:|---:|
| 5 | 3 | 4 | 3 | 2 | 2 |
| 11 | 35 | 120 | 36 | 8 | 8 |
| 17 | 462 | 2,520 | 129 | 4 | 4 |
| [53](majority-one-53.json) | 4,537,567,650 | 79,342,611,480 | 39 | 0 | 0 |
| [59](majority-one-59.json) | 68,923,264,410 | 1,343,120,024,400 | 18 | 0 | 0 |

At 5, 11 and 17 the driver also generates every subset of the required
size containing $p-1$, tries every nonzero $v$ and checks disjointness,
sizes and all powers directly. It requires equality of the full lists
of survivors. A passing word need not have a mate.

An [independent enumeration](transition.md) splits the compressed
positions, uses rational trigonometric bounds and checks containment
of the deficient color at the same time. It reproduces both exclusions.

## Reproduction

The receipt records the two list lengths, block boundaries, counts,
surviving rows and a digest of the executable output for each block.
The first two checks verify receipt structure, source and coordinate
hashes, counts and any final rows. The compiled replay checks coverage
by repeating the search. Each finished block can be resumed with the
same executable and working directory.

~~~sh
set -eu
python3 -IB majority-one.py 53 --compare majority-one-53.json
python3 -IB majority-one.py 59 --compare majority-one-59.json
D=$(mktemp -d)
c++ -O3 -std=c++17 -mpopcnt majority-one.cpp -o "$D/scan"
for p in 5 11 17
do
    python3 -IB majority-one.py "$p" --binary "$D/scan" --work "$D/work"
done
python3 -IB majority-one.py 53 --binary "$D/scan" --work "$D/work" \
    --compare majority-one-53.json
python3 -IB majority-one.py 59 --binary "$D/scan" --work "$D/work" \
    --compare majority-one-59.json
~~~
