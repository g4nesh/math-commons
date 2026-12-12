# Bounding windings by runs of extra agreements

If a ternary Legendre pair shares a color after translation or
reflection, its windings satisfy
\[
 \boxed{\displaystyle\sum_{j=1}^{(p-1)/2}D_j^2\ \le\
 \begin{cases}156 & p=53,\\194 & p=59.\end{cases}}
\]
This holds for both words without a quotient weight restriction.
Large signed overlaps at a single lag put the extra agreements in
a few consecutive runs after dilation. For those cases we can keep
the whole signed overlap list in the winding inequality.

## The six size cases

Use the [signed overlap identities](shared-winding-bound.md#three-overlaps).
Let $p=3h-1$, $n=(p-1)/2$ and write $e,c,s$ for the sizes of
the shared color $E$, extra agreements $C$ and switches $S$ after
alignment. On $C$ the mask $W$ has value $+1$ or $-1$ according to
which nonshared letter occurs. On $S$ the two words have opposite
signs, given by $\delta$ and $-\delta$. At a representative lag let
$m,a,b$ be the coefficients of $EE^*,WW^*,\delta\delta^*$.

The [six-site test](common-color-six.md) gives $c,s\ge7$.
[Eight extra agreements](common-agree-eight.md) are impossible.
The count $c$ is even if $e=h-1$ or [if $p=53$](shared-color-sum.md).
For all allowed sizes outside the table below the
[earlier integer bounds](shared-winding-bound.md#integer-certificate)
already suffice. The checker visits every such size. For each
remaining case the two rightmost columns split at a threshold $L$
for $\max_j |a_j|$.

| $p$ | $e$ | $c$ | $s$ | $L$ | All overlaps at most $L$ in magnitude | Some overlap larger |
|---:|---:|---:|---:|---:|---:|---:|
| 53 | 17 | 10 | 26 | 4 | 156 | 156 |
| 53 | 18 | 10 | 25 | 4 | 156 | 156 |
| 53 | 17 | 12 | 24 | 6 | 156 | 156 |
| 53 | 18 | 12 | 23 | 6 | 156 | 156 |
| 59 | 20 | 12 | 27 | 7 | 192 | 194 |
| 59 | 20 | 13 | 26 | 10 | 194 | 188 |

## An inequality for a prescribed list

Put $K=2e-h-1$, $N=(4hs-s^2+K(s\bmod 2))/2$. Take
$t=e/2$ for odd $s$ and $t=2$ for even $s$, and take $u=4$ for
$e=h-1$ and $u=2$ otherwise. For parameters
$(q,\alpha,\beta,r,f,g,x)$ with $q>0$, $0\le r\le3q$ and
$f,g,x\ge0$, define $\ell(a)$ as the minimum of
\[
 q(b^2+ab)-\alpha a-\beta b+r((m+e)\bmod2)
       +f\big(((a+c)\bmod 2)-ab\big)-gma+x|a|
\]
over $0\le m<e$, $b=K-3m-a$, $|b|<s$, all integral. Then
\[
\begin{aligned}
 3q\sum_j D_j^2\ \le\ &
 qN+\alpha\lfloor c/2\rfloor+\beta\lfloor s/2\rfloor
 -(3q-r)t-qcs/2 \\
 &+f(cs/2-u)+g(ec/2-2)+x\binom c2-\sum_j\ell(a_j).
\end{aligned}
\]
Indeed, this is the [integer certificate](shared-winding-bound.md#integer-certificate)
with its excess multiplier $z$ set to zero. The inequality holds
separately at every lag with its own minimum. The term in $x$
uses only $\sum |a_j|\le\binom c2$, since each unordered pair
of occupied sites contributes once up to sign. Round the bound
down to an even integer by winding parity.

For the small-overlap column, replace every minimum by the minimum
over $-L\le a\le L$ as well. The parameter rows in table order are

~~~text
 1    0    0    3    0    0    0
 5   -1    0    0    0    0    6
 1   -1   -2    3    0    0    1
 2    1    2    0    0    0    3
 7  -23   -7    0    0    3    9
17  -16  -38   51    3    0   30
~~~

For each actual list in the other column the checker takes the best
of five bounds. Set $\alpha=x=0$ and take $(q,\beta,r,f,g)$ from

~~~text
 1   -2    3    0    0
 1   -1    0    0    0
17  -38   51    3    6
 8   -8   24    3    9
32  -28   36    9   15
~~~

## Enumerating the large overlaps

Dilate the large lag to 1. If the occupied sites of $W$ form $R$
maximal runs of consecutive sites around the cycle, exactly $c-R$
edges have both endpoints occupied. Choose the sign of $a_1$.
If $d$ edges have product opposite to that sign, then
\[
                 L<|a_1|=c-R-2d .
\]
Thus at most five runs suffice. Choose their positive lengths summing
to $c$, the first sign of each run and the $d$ exceptional edges
among the internal edges. The other signs are determined.
Composition gives $|W(1)|\le1$. For even $c$ choose the first sign
positive and require sum zero. For odd $c$ choose sum one. A separate
count starts with every sign string and inserts breaks among its
equal and unequal neighbors to give the same counts for each $R$.

Insert positive gaps summing to $p-c$. For even $c$ the
[first moment](common-color-phase.md#up-to-four-further-agreements)
of $W$ must vanish modulo $p$. In the concatenated string, inserting
a gap adds the gap length times the sum of the signs following it.
This tests the moment before constructing the two masks. A
[reflected $C$](common-color-phase.md#the-three-blocks-have-the-same-binary-phase)
is impossible. Center $C$ by its site sum, so the reflection test
is just negation of the positions.

The implementation groups the ordered signed runs by cyclic restart
and reversal before placing gaps, restoring their multiplicity for the
counts. Each such change bijects the gap choices. For a surviving
centered mask, identify reversal and the allowed sign change.
Every resulting representative occurs exactly $2R$ times in the
expanded count, with $R$ choices of starting run in each direction.
There is no reflection to identify the two directions. Additional
dilations can repeat a case without affecting the bound.

| $p$ | $c$ | Signed runs | With gaps | After moment | Reflected among these | Representatives | Sorted overlap lists |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 53 | 10 | 2,286 | 131,222,670 | 2,229,041 | 809 | 224,712 | 17,971 |
| 53 | 12 | 5,014 | 271,835,517 | 5,953,094 | 16,796 | 601,796 | 156,651 |
| 59 | 12 | 1,069 | 11,996,784 | 356,128 | 8,372 | 43,803 | 17,123 |
| 59 | 13 | 27 | 1,171 | 1,171 | 27 | 286 | 149 |

There is no moment filter in the last row. Only the multiset of
signed overlaps enters the inequality, so sorting the list is exact.
The calculation gives necessary bounds. It does not establish that
any of the bounds can be attained.

## Reproduction

Run the [checker](shared-winding-runs.py) from this directory.
It uses integer arithmetic and the Python standard library.

~~~sh
python3 -IB shared-winding-bound.py
python3 -IB shared-winding-runs.py
~~~
