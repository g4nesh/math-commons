# Independent reversals and permutations at quotient weight 13

Suppose a ternary Legendre pair at 53 or 59 has quotient weight 13.
Allow independent translations, alphabet permutations and choices of
reading direction. **The distance is at least ten at 53 and at least nine
at 59.** The [two distance-eight tests](distance-eight.md) and [forward
rotation check](rotation8.md) give the bound of nine. At nine changes
the [reversal](reversal9.md) and [transposition](exchange9.md) exclusions
leave only a nonidentity forward rotation. The [distance-nine search](rotation9.md)
excludes that possibility at 53. Other relative decimations lie outside
this comparison.

## Reducing to six comparisons

Use the [binary normalization](mirror-blocks.md#three-fixed-masks) first.
Write $Y=UX$ in characteristic two, with $U$ binary and $UU^*=1$.
Pull a common permutation and a common reindexing out of the comparison,
leaving the first row unchanged. Every permutation of the nonzero
field letters is a phase rotation or a phase rotation followed by
conjugation. Write star for reversing positions, bar for conjugating
letters and dagger for both. Each row below permits every relative
translation. The phase $\alpha$ ranges over $1,\omega,\omega^2$
unless restricted.

| Compare $X$ with | Bound at 53 | Bound at 59 | Reason |
|---|---:|---:|---|
| $Y$ | 12 | 12 | [Corresponding translations](translated-distance.md) |
| $\alpha Y$, $\alpha\ne1$ | 10 | 9 | [Through seven](rotate13.md), [distance eight](rotation8.md) and [nine at 53](rotation9.md) |
| $\alpha\overline Y$ | 10 | 10 | [Transposition through eight](distance-eight.md#transposition-without-reversal) and [distance nine](exchange9.md) |
| $Y^*$ | 16 | 16 | [Plain reversal](mirror-distance.md) |
| $\alpha Y^*$, $\alpha\ne1$ | 10 | 10 | [Rotated reversal through eight](distance-eight.md#rotated-reversal) and [distance nine](reversal9.md) |
| $\alpha Y^\dagger$ | 14 | 14 | [Conjugate reversal](conjugate13.md) |

The two comparisons treated below change the sign of the second row's
lag skew. They preserve its agreement counts. The [driver](relabel13.py)
computes directed counts on the original words for each balanced result.
It treats a physical pair as a reason to stop for review.

## Rotated reversal

Center the relative reflection at zero by translating both rows. This
preserves $U$. A common phase rotation makes the deficient letter 1.
Common conjugation interchanges the nonidentity phases, so compare $X$
with $P=\omega Y^*$. Let $L(H)=(UH)^*$, extended linearly to the
four-element field. Since $L^2=1$,
\[
  Z=X+P=(1+\omega L)X,\qquad X=\omega^2 Z+LZ .
\]
Indeed the product of the two operators is $\omega^2+\omega=1$.
The support of $Z$ consists of all $d$ changed sites. Its sum of
coefficients is $\omega^2$ since $X(1)=1$. In particular $d>0$.

Try all $\binom pd$ supports for each $1\le d\le7$ and each support
representative of $U$. A site of the difference can contribute only
to itself and the 13 positions in its column of $L$. Unless these
sets cover all sites, $X$ has a zero. A partial choice with more than
14 uncovered positions per remaining site can be dropped, counting
the skipped completions by the binomial coefficient.

For each covering support try all $(3^d-(-1)^d)/4$ assignments of
nonzero letters with the required sum, as in the [rotation search](rotate13.md).
Require $X$ and then $P=X+Z$ to be nonzero at every site and check both
compositions, with deficient letters $1$ and $\omega$ respectively.
For $d\le5$ there are no covering supports at either period. The
[period-53](relabel13-53-R.json) and [period-59](relabel13-59-R.json)
receipts give the following remaining counts.

| Period | $d$ | Supports | Covering | Labeled | Nonzero $X$ | Both nonzero | Balanced | Exact skew | Pairs |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 53 | 6 | 160,702,360 | 2,373 | 431,886 | 216 | 120 | 8 | 0 | 0 |
| 53 | 7 | 1,079,001,560 | 852,265 | 466,188,955 | 21,608 | 4,720 | 186 | 0 | 0 |
| 59 | 6 | 180,229,896 | 12 | 2,184 | 8 | 8 | 0 | 0 | 0 |
| 59 | 7 | 1,364,597,784 | 21,044 | 11,511,068 | 855 | 302 | 8 | 0 | 0 |

## Transposition without reversing positions

Use the [shifted operators](translate13.md#the-shifted-operators) $V$.
By a common permutation name the fixed letter 1. The comparison then
swaps $\omega,\omega^2$ on the second row. Let $E,B=VE$ be the two
masks of 1 and $F,G=VF$ those of $\omega$ before the swap. With
$p=3h-1$ and $|E|=k$, arrange $|F|=s=2h-1-k$ by common conjugation if
needed. The [six-site bound](close13.md) gives $|D|=|E+B|\ge6$.
Each site of $D$ changes and its size is even, so $d\le7$ forces
$|D|=6$. Center $D$ and recover $E,B$ using the [even inverse](close13.md)
$M$ of $1+V$ on the primitive component.

On the complement $C$ of $E\cup B$ the letters agree after the swap
exactly where $F+G$ is one. Thus for $T\subseteq D$ and $R\subseteq C$,
\[
    F+G=T+(C\setminus R),\qquad |R|=d-6\in\{0,1\}.
\]
Try all 64 choices of $T$ and all allowed $R$. Keep even differences
$\Delta=F+G$, recover $F=M\Delta+(s\bmod 2)J$ with $J$ all ones, and
put $G=F+\Delta$. Require $E,F$ disjoint and $B,G$ disjoint, then check
both sizes. The [53](relabel13-53-C.json) and [59](relabel13-59-C.json)
receipts count the same markings for both distances.

| Period | $d$ | Centered $D$ | Markings | Choices | Even | Disjoint | Balanced | Exact skew | Pairs |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 53 | 6 | 139,910,680 | 1,392,587 | 89,125,568 | 44,562,784 | 702 | 257 | 133 | 0 |
| 53 | 7 | 139,910,680 | 1,392,587 | 2,880,462,784 | 1,440,231,392 | 2,408 | 882 | 346 | 0 |
| 59 | 6 | 180,229,896 | 1,211,900 | 77,561,600 | 38,780,800 | 279 | 97 | 65 | 0 |
| 59 | 7 | 180,229,896 | 1,211,900 | 2,817,108,800 | 1,408,554,400 | 614 | 190 | 108 | 0 |

## Checks and reproduction

The [enumerator](relabel13.cpp) records the distance followed by the
masks of $1,\omega$ in each of the two compared words, including the
relative permutation and reversal in the second. The driver recovers
the unmodified second row, checks the masks and lags and reconstructs
the output digest in each support class. The counts in each receipt
follow its table above. For the full coverage check, run the executable
from an empty working directory as in the second loop.

At periods 5 and 11 the controls independently enumerate all balanced
inputs and compare the complete sets of records. Mode R checks every
unitary operator. Mode C checks nonidentity operators, each even
difference width from two to $\min(6,p-1)$ and zero or one outside
change. The number of balanced records and pairs is counted before
identifying any further symmetries.

| Period | Mode | Jobs | Balanced | Pairs |
|---:|:---:|---:|---:|---:|
| 5 | R | 5 | 150 | 50 |
| 5 | C | 8 | 40 | 16 |
| 11 | R | 33 | 91,960 | 1,980 |
| 11 | C | 96 | 6,620 | 90 |

~~~sh
set -eu
for p in 53 59
do
    for mode in C R
    do
        python3 -IB relabel13.py "$p" "$mode" --compare "relabel13-$p-$mode.json"
    done
done
D=$(mktemp -d)
c++ -O3 -std=c++17 -mpopcnt relabel13.cpp -o "$D/solve"
for p in 53 59
do
    for mode in C R
    do
        python3 -IB relabel13.py "$p" "$mode" --work "$D/work" --binary "$D/solve" \
            --controls --compare "relabel13-$p-$mode.json"
    done
done
~~~
