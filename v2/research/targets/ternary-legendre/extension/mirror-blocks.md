# Short blocks for reflected corresponding colors at 53 and 59

Let $p=3h-1$ be 53 or 59. Suppose the quotient of a ternary Legendre pair
has weight 13 and a reflection takes one color to its corresponding color
in the other row. In the alignment below, compare $X$ with the conjugate
reversal $Y^\dagger$. Outside the matched color $E$,

* at least **14** sites agree,
* at least **13** sites disagree, increasing to **14** if $|E|=h-1$.

These are restrictions on reflections **between** rows. A reflection
stabilizing one mask **within** a row is a [different test](reflected59.md).
A [separate traversal](mirror-colors.md) now excludes all block sizes at both periods.
The [distance bound](mirror-distance.md) also treats reflections for
which no color matches.

## Three fixed masks

The minimum quotient classifications at [53](binary-unitary-53-census.md)
and [59](hermitian59.md) let us remove the scalar and shift of the second row
and apply a common dilation. The quotient in the characteristic-two ring is
then a binary mask $U$ from one of seven or four classes, with $UU^*=1$.
A star reverses positions. Each color mask $A$ maps to $UA$ in the second
row. Indeed at each site the three binary outputs have odd sum, and three
ones would give the zero field symbol. Evaluation at 1 matches the
deficient colors. The affine matching results at
[53](binary-unitary-affine-color53.md) and
[59](color-norms59.md#other-affine-multipliers) leave only reflections.

After a common translation by $-t/2$, the map $i\mapsto t-i$ becomes
$i\mapsto-i$. The quotient stays fixed. Rotate both alphabets to make the
matched letter $1$. If this letter has majority size, take the deficient
letter to be $\omega$ by conjugating both rows if needed. Conjugation
preserves the binary quotient. Write $E,F$ for the masks of $1,\omega$ in
$X$. The corresponding masks in $Y$ are $UE=E^*$ and $G=UF$.
In particular $|F|=|G|=2h-1-|E|$.

Set $L(H)=(UH)^*$ and $K=1+L$ over the binary field. With $J$ the all-ones
mask, the further agreements $C$ and disagreements $S$ of $X,Y^\dagger$
satisfy
\[
 C=F+G^*=KF,\qquad S=J+E+C .
\]
Indeed conjugate reversal swaps the two unmatched letters after reversing
positions. The distances from $X$ to $Y^*$ and $Y^\dagger$ are $|C|$ and
$|S|$ respectively. Empty blocks would make the rows affine copies,
excluded at [53](affine53-words.md) and [59](affine59-search.md).

The matrix of $L$ is symmetric, with entries $U_{-i-j}$. It squares to
the identity. Thus $K^2=0$ and $E,C,S$ belong to $\ker K$. Every column of
$K$ has even weight. For each representative the binary rank is $(p-1)/2$.
Hence the image of $K$ is the even part of $\ker K$ and is also its dual,
since $J$ is fixed and odd. In particular $|C|$ is even.

## A linear test on either short block

Let $P=F\cap C$. The signed common letters give $W=2P-C$ as an integer
polynomial. The [common-color skew equation](common-color-phase.md) for
$(X,Y^\dagger)$ is $WE^*=EW^*$. For any fixed mask $T$ define
\[
 b_E(T)=(TE^*-ET^*)/2\bmod 2,\qquad
 A_E(H)=HE^*+EH^*=E^*KH\quad\text{over }\mathbb F_2.
\]
Here the half is taken over the integers first. Its numerator is even
because $T^*=UT$ and $E^*=UE$ modulo two. The skew equation modulo four is
$A_E(P)=b_E(C)$.

Enumerate all nonempty fixed masks $T$ of size at most 12. For each, enumerate
the kernel of $K$ on its complement, keeping $E$ of size $h-1$ or $h$.
The remaining block is $R=J-E-T$ in integer notation. Require $R$ nonempty
and $C$ even. There are two choices for the role of $T$. On its sites solve
for $H=F\cap T$ by the following rules.

| Role | Required equation |
|---|---|
| $T=C$ | $A_E(H)=b_E(T)$ |
| $T=S$ | $A_E(H)=b_E(T)+CE^*$ |

For the second rule, $A_E(F)=E^*C$ and $b_E(C)=b_E(S)$ since $C+S=J-E$
over the integers. The extra term is $(|E|\bmod 2)J+EE^*+TE^*$ in the
binary ring. In particular $EE^*=UE^2$ is linear on the fixed space.
The two low bits of each integer convolution suffice for $b_E(T)$.

For each solution solve $K(F\cap R)=C+KH$ on $R$ and enumerate the entire
affine solution space. This recovers every possible $F$ for the two
equations. Disjointness from $E$ and $KF=C$ also force $G$ disjoint from
$E^*$. Require the indicated sizes of $F,G$, then the integer skew equation,
then the summed transition counts $(2h-2,2h,2h)$ at every nonzero lag.

## Counts and checks

The [53 receipt](mirror-blocks-53.json) covers 38,375 short masks and
the [59 receipt](mirror-blocks-59.json) covers 10,980. Each mask is counted
per representative. Cases count eligible choices of $T,E$ and role. The
next two columns count soluble first systems and all their solutions.
Lifts count solutions after the second system.

| Period | Role | Cases | Soluble | Choices of $H$ | Lifts | Balanced | Exact skew | Pairs |
|---:|:---:|---:|---:|---:|---:|---:|---:|---:|
| 53 | $C$ | 361,054,145 | 13,162 | 26,324 | 7,576 | 754 | 116 | 0 |
| 53 | $S$ | 251,292,802 | 6,639 | 13,280 | 3,916 | 382 | 0 | 0 |
| 59 | $C$ | 604,028,350 | 3,958 | 7,916 | 2,836 | 250 | 30 | 0 |
| 59 | $S$ | 394,742,039 | 1,371 | 2,742 | 1,520 | 162 | 0 | 0 |

Thus neither block has size 1 through 12. The parity of $C$ raises its
lower bound to 14. When $|E|=h-1$ the size of $S$ is even as well.

The [enumerator](mirror-blocks.cpp) spans the even code using independent
columns and complements it for the odd words. The [checker](mirror-blocks.py)
verifies the MacWilliams identity for the full distributions, independent
restricted ranks, and the masks, integer residues and final counts of every
reported lift. As controls it compares every stage with literal subset
enumeration for all 5 binary units at period 5 and all 33 at period 11,
covering respectively 15 and 1,023 nonempty blocks of size at most
$\lfloor p/2\rfloor$. The [short check](mirror-blocks-summary.py) verifies
source hashes, representative lists, distributions and totals. It does
not repeat elimination. For a full replay start with an empty directory.
The [runner](mirror-blocks-run.py) resumes verified batches of 128 masks.

~~~sh
python3 -IB mirror-blocks-summary.py mirror-blocks-53.json mirror-blocks-59.json
D=$(mktemp -d)
c++ -O3 -std=c++17 -mpopcnt mirror-blocks.cpp -o "$D/solver"
for p in 53 59; do
  python3 -IB mirror-blocks-run.py "$D/work" "$p" --binary "$D/solver" \
      --compare "mirror-blocks-$p.json"
done
~~~
