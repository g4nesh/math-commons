# When two rows first use at most two coefficient values

Let $X,Y$ be a ternary Legendre pair at $p=53$ or 59, with the deficient
letter in each row named 1. Reduce modulo two. For a unit $R$ in the
cyclic ring over $\mathbb F_4$ write $d(R)$ for the least $k>0$ such
that $R^k$ uses at most two coefficient values, counting zero if present.
All powers here are cyclic convolution powers. Put
\[
 H=XX^\dagger=YY^\dagger,\qquad U=Y/X,\qquad W=Y^\dagger/X,
 \qquad e=\min\{k>0:H^k\text{ is binary}\}.
\]
Dagger conjugates coefficients and reverses positions. Compare the
[primitive overlap norms](color-quotient.md) of the three colors in
each row.

* **One cross-row match forces $d(X)=d(Y)$.** This synchronizes all
  the exponents using at most two values, since they are the multiples
  of the first one.
* **Two colors in $X$ have the same norm exactly when $d(X)=e$.**
  The analogous condition holds for $Y$. There are five cross-row
  matches exactly when $d(X)=d(Y)=e$.
* If $H^k$ is binary, and any two of $X^k,Y^k,U^k,W^k$ use at most
  two values each, then **all four** do.

## A common part of the two orders

Write $Q=2^{(p-1)/2}$. The group of nonzero elements of the binary
primitive field modulo the three phases has order $EF$ as follows.

| $p$ | $E$ | $F$ |
|---:|---:|---:|
| 53 | $Q+1=5\cdot53\cdot157\cdot1613$ | $(Q-1)/3=2731\cdot8191$ |
| 59 | $Q-1=233\cdot1103\cdot2089$ | $(Q+1)/3=59\cdot3033169$ |

The factors in each row are distinct primes. Use the two primitive
evaluations $R_+,R_-$ with $\omega$ sent to $\rho,\rho^2$, respectively,
and put $t(R)=R_-/R_+$. The rows are [units](shift-ratio.md#primitive-evaluations).
By the [coefficient criterion](shift-orders53.md#testing-the-number-of-values),
$d(R)$ is the order of the class of $t(R)$ modulo phases. The criterion
works for any unit since it tests constancy of a coefficient list.

Raising to $Q$ reverses the primitive root. It fixes $\rho$ at 53
and interchanges $\rho,\rho^2$ at 59. Thus
\[
 t(R^\dagger)=
 \begin{cases}
 t(R)^{-Q}&p=53,\\
 t(R)^Q&p=59.
 \end{cases}
\]
In the cyclic quotient of order $EF$ this fixes the component of
order dividing $E$ and inverts the component of order dividing $F$.
So $t(H)$ represents the square of the first component of either
row. The two first components agree since $E$ is odd. In fact
$t(H)$ itself has order dividing $E$, by the exponents $1-Q$ and
$1+Q$ above. Since $H(1)=1$, the coefficients of $H^k$ are binary
exactly when $t(H)^k=1$. Indeed the two primitive evaluations then
agree and coefficient conjugation fixes the principal value too.
As $3\nmid E$, the common first component has order exactly $e$.

Write $g,h$ for the second components of $X,Y$. Then the four
integers
\[
 f_X=d(X)/e,\quad f_Y=d(Y)/e,\quad b_U=d(U),\quad b_W=d(W)
\]
are respectively the orders of $g,h,h/g,1/(gh)$ in the group of
order $F$. **Any two of these four integers have the same least
common multiple as all four.** Indeed for each prime dividing $F$,
if two of the four elements project to the identity, all four do.
Even the last two suffice since $g=h$ and $gh=1$ imply $g=h=1$
in a group of odd order. Thus every prime of $F$ divides zero,
three or four of the integers. This proves the assertion on $k$.

## Reading off the matches

The [quotient rules](color-quotient.md) give a match exactly when
$b_U=1$ or $b_W=1$. Then $h=g$ or $h=g^{-1}$, so $f_X=f_Y$.
Both rules apply exactly when $g=h=1$, giving five matches.

For the internal test put $P=XX^*$ with star denoting ordinary
reversal. The [mask formula](color-norms59.md#two-roots-determine-the-possibilities)
gives the primitive norm of the mask of $\lambda$ as
\[
         H+\overline H+\lambda P+\lambda^{-1}\overline P.
\]
Equality for distinct $\lambda,\mu$ is equivalent to
$t(P)=\lambda\mu$ at the first evaluation, identifying the letters
with their images there. The masks are binary, so this evaluation
suffices. Each phase is the product of just one unordered pair of
distinct nonzero letters. Now $t(P)=t(X)^2/t(H)$ since
$X^*=\overline{X^\dagger}$. Its class is $g^2$, trivial exactly when
$f_X=1$. This proves the internal test.

At period 59 an internal repetition also [rules out a primitive match](adjoint59.md#repeated-color-norms) between that row and its conjugate reflection at either factor, even with a shift and phase.

## Consequences at the two periods

* At 53, if $e\le8064$, then both $d(X)$ and $d(Y)$ are at least
  $2731e$. The [single-row exclusion](shift-orders53.md) gives
  $d(X),d(Y)>8064$, so neither $f_X$ nor $f_Y$ is 1. Neither row
  repeats a norm. At least one quotient needs exponent at least
  2731. In particular if the [fifth power of $H$ is binary](color-ratio-multipliers.md),
  then $e=5$ since [some winding is odd](even-windings53.md).
  The first exponent for either row is at least 13,655.
* At 59 with all windings even, $H$ is binary and $e=1$. The
  [order modulo phase and shift](shift-ratio.md#three-ratios-at-59)
  is 3,033,169 for both rows. This prime divides both $f_X,f_Y$
  and therefore divides $b_U$ or $b_W$. For at least one of the
  two quotients every positive power below that prime uses at
  least three values.

## Controls

Run `python3 -IB power-orders.py`. The [checker](power-orders.py) powers
coefficient lists directly, verifies the factorizations and tests
maximal proper divisors of the computed orders. At 5 and 11 it
takes all balanced unit rows with the deficient positions summing
to zero modulo the period. It compares every unordered pair with
equal reduced autocorrelation, including self-comparisons.

| Period | No matches | Three matches | Five matches |
|---:|---:|---:|---:|
| 5 | 0 | 0 | 4 |
| 11 | 520 | 1,805 | 240 |

In each of the [three larger controls](color-quotient.md) at 53 and
59 the tuple $(e,f_X,f_Y,b_U,b_W)$ is $(E,F,F,1,F)$. Replacing $Y$
by $Y^\dagger$ exchanges the last two entries. These are controls
of the reduced equations only.
