# When the deficient letters agree at period 59

At any relative shift and phase for which the difference vanishes at a
primitive root over the four-element field, [completion through weight
16](asymmetric59-lift.md) requires at least 17 changed positions.
**If the two deficient letters agree after the alignment, the principal
sum alone then rules out 17.** In particular the
[rank-29 case](primitive-zero-alignments59.md) cannot attain weight 17.

The extra step uses just the short-word counts and a transitive group
on the extended code. It requires no completion test at weight 17. The [full weight-17
search](asymmetric59-weight17.md) also excludes 17 for distinct deficits.

## Coordinate sums in the extended code

Fix a primitive root $z$ with $Q(z)=\omega$, where $Q$ is the binary mask
of the nonzero squares, and $\omega^2+\omega+1=0$. The other factor gives
the same counts by conjugating the alphabet. Consider all words
$D=A+\omega B$ with binary planes $A,B$ and $D(z)=0$. Append the coordinate
$D(1)$ at infinity. Call the extended planes $A',B'$. Each has even weight.

On the projective line let $H_{xy}$ be the indicator that
$\det(v_x,v_y)$ is a nonzero square, using $v_x=(x,1)^T$ and
$v_\infty=(1,0)^T$. Write $J_s$ for the all-ones vector of length $s$.
Irreducibility of the binary cyclotomic polynomial gives
$A=QB+eJ_{59}$ for some bit $e$, with cyclic convolution on the right.
The finite entries of $HB'$ give $QB$, and the entry at infinity gives
the parity of $B$. Since $Q$ has odd weight, the extended condition is
exactly
\[
             A'=HB'+eJ_{60},\qquad |B'|\equiv0\pmod2 .
\]

The [determinant calculation](singular59-projective.md#why-the-three-blocks-move-together)
uses only even block size. For any projective change $g$ it gives
\[
             H(gB')=g(HB')+c\,gB'+T J_{60}
\]
where $c$ records a nonsquare determinant and $T$ is constant across
coordinates. Thus the transformed extended word has planes
$gA'+c\,gB'$ and $gB'$. When $c=1$ this includes conjugation of every
letter. In either case support moves by $g$. The group is transitive on
the 60 points. This symmetry applies to the code. A projective change
need not preserve the integer lag equations of a pair.

Let $A_j$ count length-59 codewords of weight $j$ and $Z_j$ count those
among them with $D(1)=0$. At extended weight $j$ the words with a nonzero
coordinate at infinity number $A_{j-1}-Z_{j-1}$. The words with a zero
there number $Z_j$. By transitivity their ratio is $j$ to $60-j$, so
\[
               j Z_j=(60-j)(A_{j-1}-Z_{j-1}) .
\]
Starting from $A_0=Z_0=1$, the [audited populations](primitive-distance-audit.md#every-short-primitive-zero-word-up-to-affine-symmetry)
give these counts for one primitive factor.

| Weight | All words | Sum zero | Sum nonzero |
| ---: | ---: | ---: | ---: |
| 14 | 5,133 | 0 | 5,133 |
| 15 | 35,931 | 15,399 | 20,532 |
| 16 | 56,463 | 56,463 | 0 |
| 17 | 277,182 | 0 | 277,182 |
| 18 | 841,812 | 646,758 | 195,054 |
| 19 | 4,475,976 | 420,906 | 4,055,070 |

Equivalently, every weight-16 word has sum zero. A weight-17 word of
sum zero could be extended, moved so that a nonzero symbol lies at
infinity, and punctured to give a weight-16 word of nonzero sum.

A balanced physical word has multiplicities $19,20,20$, so its sum in
characteristic two is exactly its deficient letter. The difference
between aligned words has sum zero precisely when those letters agree.
The pair exclusions through weight 16 and the zero in the weight-17 row
now prove the stated bound.

## Missing letters at weight 17

All four symbol counts of an extended word are congruent modulo four.
Indeed $H+H^T$ is one off the diagonal and zero on it. Thus, modulo two,
\[
 |A'\cap B'|=(B')^T H B'=\binom{|B'|}{2}=|B'|/2 .
\]
Writing $n_c$ for the number of occurrences of $c$, this gives
$n_{\omega^2}\equiv n_\omega\pmod4$. Scalar multiplication cycles the
three nonzero symbols, and the length 60 gives the same congruence for
the number of zeros.

A weight-17 word appends a nonzero symbol, so $n_0=42$. The nonzero
counts therefore sum to 18 and are each 2 modulo four. The sorted
possibilities are $(2,2,14),(2,6,10),(6,6,6)$. The first is impossible.
Scale so the two small colors form $B'$. By a projective change its four
sites can be sent to $\{\infty,0,1,t\}$ with $2\le t\le58$.
Conjugation preserves the plane $B'$ and the number of ones of $A'$
outside it. On the other 56 sites, the weight of $HB'$ is obtained by
counting those $x$ for which an odd number of $x,x-1,x-t$ are squares.
The 57 possibilities give the following histogram.

| Weight | 22 | 24 | 26 | 28 | 30 | 32 | 34 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Choices of $t$ | 9 | 3 | 12 | 9 | 12 | 3 | 9 |

Neither this weight nor its complement in 56 can equal 14. Hence the
extended counts must be **$(2,6,10)$ or $(6,6,6)$**. In the finite word
the nonzero symbols are the missing letters at changed sites. To recover
the extended counts, add one copy of the third letter distinct from the
two deficient letters. The [six projective orbits](primitive-zero-extended18.md)
sharpen this to counts $(6,6,6)$ in every case.

For a fixed orientation of the changes, subtract the second row's
changed-letter counts from the first row's. The common sites cancel.
The resulting vector must have $-1$ at the first deficient letter,
$+1$ at the second and zero at the third. Every admissible orientation
at weight 17 therefore determines a unique ordered pair of deficits.

## Replay

The [checker](primitive-zero-extension59.py) enumerates all 4,096 words
over one primitive factor at 11 by direct generator multiplication,
checks three generators of the projective action, and compares the
recurrence to direct counts. At 59 it replays the recurrence and the
57 four-site calculations. It also checks all six archived weight-16
representatives by polynomial division, verifies their orbit masses and
checks their sums directly. The optional catalog check directly verifies
sums, extended compositions and orbit masses at 59.

~~~sh
python3 -IB primitive-zero-extension59.py
D=$(mktemp -d)
c++ -std=c++17 -O3 -mpopcnt primitive-distance-audit.cpp -o "$D/audit"
"$D/audit" --orbit59 > "$D/c59"
python3 -IB primitive-zero-extension59.py --catalog59 "$D/c59"
~~~
