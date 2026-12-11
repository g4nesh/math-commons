# Further agreements when corresponding colors are reflected at 53

Suppose a period-53 ternary Legendre pair has a weight-13 quotient, and a
reflected site map matches a color in one row with its corresponding color
in the other. After aligning those colors as below, compare the first row
$X$ with the conjugate reversal $Y^\dagger$. **At least eight further sites
agree outside the matched color.** Equivalently the Hamming distance from
$X$ to the plain reversal of $Y$ is at least eight in this alignment.

Remove the scalar and shift of the quotient from the second row and apply a
common dilation to choose one of the seven [binary representatives](binary-unitary-53-census.md)
$U$. Write $*$ for reversal of positions and $J$ for the all-ones mask. If
the matching reflection is $j\mapsto t-j$, translate both rows by $-t/2$
in $\mathbb F_{53}$. This leaves $U$ fixed. Rotate both alphabets so the
matched letter is 1. Its masks are now $E$ in $X$ and $UE=E^*$ in $Y$.
Conjugate reversal preserves autocorrelation, so $(X,Y^\dagger)$ is a pair
with common color $E$.

A [larger search at both lengths](mirror-blocks.md) now gives at least 14
further agreements and at least 13 disagreements in this alignment.

## The two blocks outside the matched color

Let $C$ contain the further agreements of $X,Y^\dagger$ and $S$ the
disagreements. In the binary cyclic ring put $L(f)=(Uf)^*$. This is an
involution because $UU^*=1$, and fixes both $J$ and $E$. Let $F$ be the
mask of $\omega$ in $X$. The $\omega^2$ mask is $J+E+F$. Conjugation
exchanges these two colors, so the $\omega$ mask in $Y^\dagger$ is
$J+E+L(F)$. Consequently
\[
      C=(1+L)F,\qquad S=J+E+C .
\]
Both blocks are fixed by $L$. The augmentation of $C$ is zero, so its size
is even. If $C$ were empty, $Y^\dagger$ would equal the entrywise conjugate
of $X$, making $Y$ the plain reversal of $X$. If $S$ were empty, $Y$ would
be the conjugate reversal of $X$. The [affine-copy exclusion](affine53-words.md)
rules out both pairs.

For each $U$, the column sum at indices of a fixed block vanishes in
$1+L$. Split a candidate of weight at most six into its smallest
$\lfloor w/2\rfloor$ sites and the rest. The two halves must have equal
column sums, so a table of subsets of at most three sites suffices.
The [enumerator](binary-unitary-mirror-blocks53.py) finds no nonempty
fixed block of weight at most five. The only weight-six blocks have
$U=175925667430658$ and are
\[
    \{1,3,6,10,15,22\},\qquad \{9,12,16,24,36,48\}.
\]

For $i\in C$, give $W_i$ the sign $+1$ or $-1$ of its common letter
$\omega$ or $\omega^2$, and set $W_i=0$ elsewhere.
The [integer skew equation](common-color-phase.md) is $EW^*=WE^*$.
We have $W(1)=0$ because the two original rows have the same color
multiplicities and conjugation reverses the signs in the second row.
At the switched sites the two contributions cancel. Differentiate the
skew equation at $Z=1$ modulo 53. Since $|E|=17$ or 18, this gives
$\sum_i i W_i=0\pmod{53}$. A six-site $C$ would therefore split into two
triples of equal sum. Neither displayed set admits such a split. This
proves the bound of eight. For the six other support classes the fixed-block
test also gives $|S|\ge7$, improving to eight when $|E|=17$ by parity.

## Checking a proposed partition

For specified $E,C,S$, the only unknown mask needed to recover the two rows
is $F\subseteq C\cup S$. Write $P=F\cap C$, $D=F\cap S$, and
$e=|E|$. Keep $(1+L)F=C$. The signed common and switched words are
$2P-C$ and $2D-S$. Substituting these into the two
[common-color equations](common-color-phase.md) modulo four yields
two more binary linear equations in $F$:
\[
\begin{aligned}
 PE^*+EP^* &=(CE^*-EC^*)/2,\\
 PC^*+CP^*+DS^*+SD^* &=
 \big[3EE^*+CC^*+SS^*-72-(2e-19)J\big]/2 .
\end{aligned}
\]
The halves are formed on integer coefficients before reduction modulo two.
The right sides are integral: fixed blocks satisfy $CE^*=EC^*$ modulo
two, and $S=J+E+C$ then gives $EE^*+CC^*+SS^*=J$ there. After solving
the linear equations, the compositions and the full integer lag counts
remain to be checked.

~~~sh
python3 -IB binary-unitary-mirror-blocks53.py
~~~
