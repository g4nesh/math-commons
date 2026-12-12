# Two exclusions at distance eight for quotient weight 13

At periods 53 and 59 take the [six relative comparisons](relabel13.md)
of a ternary Legendre pair after removing the quotient scalar. Two of
the lower bounds improve from eight to nine.

* If the rows are read in opposite directions, **at least nine sites
  differ** even after arbitrary shifts and alphabet permutations.
  The [distance-nine calculation](reversal9.md) raises this to ten.
* In the same direction a relative transposition of letters also
  leaves at least nine differences. A [further check](exchange9.md)
  raises that bound to ten.

Thus distance eight would require a nontrivial [phase rotation without
reversal](rotate13.md). The [separate rotation check](rotation8.md#coverage)
excludes this at 53. The remaining case at 59 is open. The counts below measure candidates in
the stated normalizations, before dividing by all symmetries.

## Rotated reversal

Use the [reduction to a sparse difference](relabel13.md#rotated-reversal)
with $P=\omega Y^*$, $L(H)=(UH)^*$, $Z=X+P$ in the four-element field.
Here $U$ is the binary quotient, star reverses positions, and $\omega$
is a root of $\omega^2+\omega+1=0$. The mask $Z$ is nonzero at the
eight selected sites. The identities
\[
 X=\omega^2 Z+LZ,\qquad P=\omega Z+LZ,\qquad Z(1)=\omega^2
\]
give 1,640 label assignments per support.

The [enumerator](reversal8.cpp) loops over all eight-subsets. A selected
site contributes to itself and to the sites in the corresponding column
of $L$. Only supports whose contributions cover the circle can work.
For a covering support, label the sites in increasing order. For each
position $j$ form the subset of columns contributing to $(LZ)_j$.
Precompute the following tests as bit sets over the 1,640 assignments
for every possible subset of columns.

* Outside the support the sum of their labels must be nonzero.
* At selected site $i$, the sum must be either zero or its label
  $Z_i$. Those are the two values that differ from both $\omega Z_i$
  and $\omega^2 Z_i$.

Intersecting the bit sets gives exactly the assignments for which both
words have no zero coordinates. Recover the words and check both
compositions and all lag conditions in the original reading directions.

| Period | Supports | Covering | Labeled | Both nonzero | Balanced | Exact skew | Pairs |
|---:|---:|---:|---:|---:|---:|---:|---:|
| [53](reversal8-53.json) | 6,204,258,970 | 57,830,682 | 94,842,318,480 | 97,096 | 3,192 | 0 | 0 |
| [59](reversal8-59.json) | 8,869,885,596 | 4,945,480 | 8,110,587,200 | 12,240 | 298 | 0 | 0 |

The other reversed comparisons already require [16 changes](mirror-distance.md)
or [14 changes](conjugate13.md).

## Transposition without reversal

Use the [marked color reduction](relabel13.md#transposition-without-reversing-positions).
Let $p=3h-1$, $V$ a shifted binary operator, $E,B=VE$ the masks
of the fixed color with $|E|=|B|=k$. Write $F,G=VF$ for the next
color in the original words, named so that $|F|=|G|=s=2h-1-k$.
The [six-site bound](close13.md) and parity restrict
$D=E+B$ to width $w=6$ or $8$. Here mask addition means symmetric
difference. Put $K=E\cup B$ and $C=K^c$. At distance eight
\[
 \Delta=F+G=(C\setminus R)\cup T,\qquad
 R\subseteq C,\quad |R|=8-w,\quad T\subseteq D .
\]
The operator $M$ is the even inverse of $1+V$ on the primitive
component. Center $D$ by requiring its site sum to vanish modulo $p$.
There are $\binom pw/p$ possibilities since $w$ is invertible. The
[search](exchange8.cpp) splits the ordered list of sites in two equal
halves. It groups suffixes by their sum and decreasing minimum site.
For a prefix use precisely the suffixes of opposite sum starting above
its last site. Add the two partial images to obtain $MD$ and choose
the unique one of $MD,MD+J$ of size $h$ or $h-1$ if possible, with $J$
the full mask. Keep this $E$ if $B=E+D$ has the same size.

For each such marking let $Q=C\setminus R$. Parity fixes
$F=M(Q+T)+(s\bmod2)J$. Disjointness of $E,F$ and of $B,G$ is
equivalent to $F\cap K=B\cap T$. Consequently the only equations
on $T$ before the final size and lag checks are
\[
 \begin{aligned}
 (MT\cap K)+(T\cap B)&=(MQ+(s\bmod2)J)\cap K,\\
 |T|&\equiv |Q|\pmod 2 .
 \end{aligned}
\]
Use one column for each site of $D$, with one extra bit for parity.
Reduce the columns once for the marking. For each $R$ reduce the
right side, skipping an inconsistent system. A particular solution
plus all sums of kernel basis vectors gives every admissible $T$
exactly once. The number of choices before these equations is
$2^w\binom{p-k-w/2}{8-w}$ per marking. Exactly half have even
$|\Delta|$. These two counts are calculated directly.

| Period | Width | Centered masks | Markings | Choices | Even | Disjoint | Balanced | Exact skew | Pairs |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| [53](exchange8-53.json) | 6 | 139,910,680 | 1,392,587 | 45,116,509,184 | 22,558,254,592 | 38,582 | 8,990 | 1,508 | 0 |
| 53 | 8 | 5,401,551,610 | 40,423,920 | 10,348,523,520 | 5,174,261,760 | 6,194 | 2,072 | 938 | 0 |
| [59](exchange8-59.json) | 6 | 180,229,896 | 1,211,900 | 49,759,891,200 | 24,879,945,600 | 12,173 | 2,880 | 734 | 0 |
| 59 | 8 | 8,869,885,596 | 44,855,907 | 11,483,112,192 | 5,741,556,096 | 2,182 | 774 | 482 | 0 |

The [reflection check](exchange8-check.py) finds a simultaneous reflection
of both masks between the original rows for **every** skew survivor.
It checks agreement counts directly. All 2,446 survivors at 53 and
1,216 at 59 fail by lag six.

## Controls and replay

The [reversal driver](reversal8.py) repeats distance seven, comparing
the covering and joint nonzero counts, the full balanced lists and
lag results to the earlier receipts. The [transposition driver](exchange8.py)
repeats distances six and seven for width six and compares all counters
and balanced lists. Both use the [original directed tests](relabel13.py)
on all balanced records. Each supports resuming checkpoints with the
same executable. A physical pair at either target period stops the run.

At 5 and 11 the reversal controls use all binary unitary operators,
testing distances five and eight respectively. Direct enumeration gives
10 and 36,960 balanced records, with 10 and zero pairs. For the
transposition use every such operator except the identity and every
positive even width up to eight smaller than the period. Check zero
through two additional changes, stopping at distance eight or the
period. The 8 and 128 cases give 48 and 14,260 balanced records with
16 and 150 pairs. Both controls require exact agreement of the lists.

The first commands check the receipts, digests and balanced records.
The second loop repeats the enumerations, including the small controls.

~~~sh
set -eu
for p in 53 59
do
    python3 -IB reversal8.py "$p" --compare "reversal8-$p.json"
    python3 -IB exchange8.py "$p" --compare "exchange8-$p.json"
done
python3 -IB exchange8-check.py
D=$(mktemp -d)
for name in reversal8 exchange8
do
    c++ -O3 -std=c++17 -mpopcnt "$name.cpp" -o "$D/$name"
    for p in 53 59
    do
        python3 -IB "$name.py" "$p" --binary "$D/$name" --controls \
            --work "$D/$name-work" --compare "$name-$p.json"
    done
done
~~~
