# A shared majority color at 53 forces different deficient letters

At period 53 rotate each row so that its deficient letter is 1.
For **any quotient weight**, the two sets of positions of $\omega$
cannot be translates. The same holds for the two sets of positions
of $\omega^2$. Nor can the $\omega$ positions in one row be a
reflection of the $\omega^2$ positions in the other. The reflection
claim follows by conjugating and reversing the second word, which
preserves its ordered autocorrelations and exchanges the two
majority labels.

## A congruence for the extra agreements

Assume the two words share an entire color after translation. For
this calculation, rotate each alphabet to put the shared color at 1.
Write $E$ for its positions, $e=|E|$, and $C$ for the other agreements.
On $C$ put $W_i=1$ for a common $\omega$ and $W_i=-1$ for a common
$\omega^2$. Set $W_i=0$ elsewhere. Then
\[
                       4 \mid e W(1),
   \qquad W(1)=\sum_i W_i .
\]
This step works at **both 53 and 59**.

In fact put $H=E^*W$, with star reversing the cyclic index. The
[integer skew equation](four-frontier-shared.md#the-common-letter-reduces-the-search-dimension)
gives $H=H^*$. Also $H_0=0$ by disjointness. Thus
\[
                 e W(1) = 2\sum_{j=1}^{(p-1)/2} H_j .
\]
Modulo two we have $H=E^*C=D$, by the [shared-color parity identity](common-color-parity.md).
If $F$ is the first row's $\omega$ mask, the sum of the winding
coefficients $D_j$ over those representatives equals $e|F|$ modulo
two. Indeed each pair of positions from $E$ and $F$ contributes once
with one sign or the other. The product is even since only one letter
has odd multiplicity. This proves the congruence.

## Consequences

The sum $W(1)$ is the average of the two rows' excesses of $\omega$
over $\omega^2$, since the switches cancel. It is zero if the common
color is deficient. Otherwise it is $0$ for distinct deficient letters
and $\pm1$ for equal ones. The two target majority sizes are 18 and 20.
The congruence therefore forces $W(1)=0$ at 53 and permits all three
values for a shared majority at 59.

Consequently at 53 the two nonshared letters have **equally many
agreements**. In particular $|C|$ is even. Whenever $W(1)=0$, the
two sets of agreement positions also have equal sums modulo $p$.
Indeed by symmetry $\sum_j j H_j=0\bmod p$, while expanding the
product gives $e\sum_i i W_i-W(1)\sum_{i\in E}i$. Here $e$ is
invertible modulo $p$.

A shared majority at 53 leaves 35 other sites, so the number of
switches is odd and [at least nine](common-color-seven.md). To
recover the opening claim, a translation matching like majority
labels when both deficient letters are 1 would require the *same*
rotation for the two rows to name their common majority 1. Their
deficient letters would still agree, contradicting the congruence.
The calculation leaves translations matching unlike majority labels
and reflections matching like labels open without further assumptions.

## Checking the hypotheses separately

The [four controls](shared-color-sum.py) are balanced row pairs with
opposite winding profiles and equal autocorrelations modulo two.
They all fail some real lag equations. The script checks the signed
overlaps, congruence and first moments directly. The final row
illustrates why this argument alone cannot force equal numbers at 59.

| Period | Shared size | Common $\omega$ | Common $\omega^2$ | $W(1)$ | Half sum of $H$ | Failed ordered lags |
|---:|---:|---:|---:|---:|---:|---:|
| 29 | 9 | 3 | 3 | 0 | 0 | 24 |
| 29 | 10 | 3 | 3 | 0 | 0 | 24 |
| 53 | 18 | 3 | 3 | 0 | 0 | 50 |
| 59 | 20 | 3 | 2 | 1 | 10 | 46 |

~~~sh
python3 -IB shared-color-sum.py
~~~
