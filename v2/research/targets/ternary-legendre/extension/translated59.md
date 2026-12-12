# Translated colors at two exceptional alignments with the same shift

**At period 59, if the pair has two exceptional alignments with equal
shifts, no whole color class in one row is a translate of any color
class in the other.** Together with the [reflection exclusion](aligned59.md),
this gives the same conclusion for every translation or reflection of the
sites in this branch. The [multiplicative search](multiplier59.md) excludes
the other 56 multipliers, so the conclusion holds for all affine maps.

## Determining two masks from one

At period 59 write $A$ for the nonzero quadratic residues as a binary
polynomial and $A^*$ for their negatives. Use the [six equal-shift
quotients](primitive-zero-quotients59.md#coefficient-profiles). Remove the
scalar of the binary primitive part from $Y$. In this normalization a
translation can never match **corresponding** labels. At a primitive binary
root that would make the multiplier a monomial after cancelling a nonempty
proper indicator, [which is impossible](color-norms59.md#the-orientation-of-the-matching-map).
This leaves matches between different labels.

Shift $Y$ so the two masks are equal. A common phase rotation and possible
simultaneous conjugation let us call their letters $1$ in $X$ and $\omega$
in $Y$. The primitive multiplier in the characteristic-two ring is
$V=Z^q A$ or $Z^q A^*$. For each letter, the corresponding indicator in $Y$
is obtained from that in $X$ by multiplication by $V$, plus a possible
constant $J$. This follows from the [binary mask rule](color-norms59.md).
The constant is set by the two weight parities.

Write $E$ for the matched mask, $D$ for the $\omega$ sites in $X$ and
$T$ for the $1$ sites in $Y$. Since $VV^*=1$, the masks obey
\[
 D=V^*E+aJ,\qquad T=VE+bJ,\qquad E\cap(D\cup T)=\varnothing.
\]
When $e=|E|=19$, require $a=b=1$ and $|D|=|T|=20$. When $e=20$, use
all four bit pairs and require $|D|=20-a,\ |T|=20-b$. The last color in
each row is now determined.

If $q=0$, the binary sum $D+T$ is $E+(e+a+b)J$ since $A+A^*=1+J$.
Disjointness from $E$ forces this sum to be $E^c$. Thus outside $E$
exactly one of $D,T$ is present at every site. After rotating $Y$ by
$\omega^2$ to give the matched sites letter 1, both words agree at all
sites. This is an [excluded phase copy](affine59-search.md).
For nonzero $q$, apply a common dilation by $q^{-1}$. This makes $q=1$
and leaves the two residue orientations to test. Negation interchanges
the two sets because $-1$ is a nonsquare.

## A prefix search with linear constraints

A common translation preserves the mask equations. Of all cyclic readings
of $E$, choose the one in which every nonempty proper prefix of length $j$
has more than $je/59$ selected sites. This reading exists and is unique.
The partial sums with increments $59E_i-e$ add to zero over a full cycle
and are distinct modulo 59 before the final step. Start just after their
minimum.

Start with all triples $(E,D,T)$ satisfying the two binary image equations
and the required parity of $E$. A basis for the free changes of $E$ toggles
one of the first 58 sites together with the last, and the changes of $D,T$
are their images. The [enumerator](translated59.cpp) extends the prefix by
either bit compatible with the strict lower bound and final weight. Impose
that bit on $E$ by eliminating one basis vector if necessary. At a selected
site also impose zero there in $D$ and $T$. Inconsistency prunes the branch.

Once the number of free bits is at most the chosen cutoff, visit the entire
remaining space by a Gray traversal and check disjointness, all three sizes
and the canonical cyclic reading. Every retained triple determines a pair
of balanced words. After rotating the second word as above, the signed
common letters outside $E$ are $D-T$ over the integers. Check the [skew
equation](common-color-phase.md) $E(D-T)^*=(D-T)E^*$ and finally every
integer lag count.

## Results

The two orientations use $V=ZA$ and $V=ZA^*$ respectively. The counts
below are canonical triples in each case. Each triple determines the
letters at all sites of both rows.

| $e$ | $a$ | $b$ | Balanced for $ZA$ | Balanced for $ZA^*$ | Pass skew in either orientation |
|---:|---:|---:|---:|---:|---:|
| 19 | 1 | 1 | 13 | 15 | 0 |
| 20 | 0 | 0 | 255 | 232 | 0 |
| 20 | 0 | 1 | 2 | 7 | 0 |
| 20 | 1 | 0 | 2 | 7 | 0 |
| 20 | 1 | 1 | 391 | 391 | 0 |

Two scalar tests certify the final rejection. The skew equation makes
the signed histogram of differences $x-y$, with $x$ drawn from $D-T$
and $y$ from $E$, symmetric. Its odd moments must vanish modulo 59.
For $W=D-T$, denote the raw moments by $W_j=\sum_x x^j W(x)$, and
similarly for $E_j$. The first and third tests require
\[
 W_1E_0-W_0E_1=0,\qquad
 W_3E_0-3W_2E_1+3W_1E_2-W_0E_3=0\pmod{59}.
\]
Of 1,315 balanced triples, 1,296 fail the first test and **all 19**
remaining fail the third. The [compact list](translated59-masks.txt)
holds one decimal bit mask per $E$, grouped by the five table rows
for $ZA$ followed by the same five for $ZA^*$. The [moment check](translated59-moments.py)
reconstructs $D,T$, verifies the digest of the sorted triples and
performs both the moment and digit checks. Completeness of the list
uses the prefix traversal above.

The [checker](translated59.py) reconstructs every reported triple by direct
cyclic operations and counts all directed digit transitions at every lag.
The two cutoffs 7 and 9 give exactly the same sets of triples. Reversing
the sites and swapping $D,T$ interchanges $a,b$ because $V$ and $V^*$ are
reversals of one another. Restoring the canonical translation reproduces the
whole set for the swapped flags. At period 11 the same tests with cutoffs
2 and 6 agree with direct enumeration of every possible $E$ of size 3 or 4.

The [receipt](translated59-results.json) records both traversals and a
digest of the sorted triples for each case. With an existing work directory,
omit the binary to check previously saved outputs alone.

~~~sh
python3 -IB translated59-moments.py
D=$(mktemp -d)
c++ -O3 -std=c++17 -mpopcnt translated59.cpp -o "$D/search"
python3 -IB translated59.py "$D/cases" --binary "$D/search" --compare translated59-results.json
python3 -IB translated59-moments.py --work "$D/cases"
~~~
