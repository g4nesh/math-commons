# Integer overlap test for a shared color and winding eight

At period 59, suppose the autocorrelation has just one nonreal lag
up to sign and some color in one row translates to a color in the
other row. Then **the absolute winding is 2, 4 or 6**. We exclude
eight below. The [short integral polynomial argument](single-common59.md)
excludes ten. The [parity argument](common-color-parity.md) independently rules out
a shared color at every magnitude under the single-lag hypothesis.

## Enumerating the short polynomials

Keep the notation and normalization of that argument with $a=8$.
It gives a nonzero integer vector $(v_1,\ldots,v_{29})$ satisfying
\[
 \sum v_j^2\le9,\qquad \sum jv_j\equiv 0,\pm3\pmod {59}.
\]
The first nonzero entry can be taken positive. The [enumerator](single-common-threshold.cpp)
chooses nonzero indices in increasing order. At each step it tries
every affordable magnitude $d\in\{1,2,3\}$. To finish the list, solve
for the signed final index using the inverse of $d$ modulo 59 and
each permitted residue. There is a unique signed representative
between $-29$ and 29. Require its absolute value to exceed the previous
index. To continue the list instead, try both signs subject to the
initial sign convention and reserve at least one unit of cost.

Independently, the [checker](single-common-eight59.py) appends all
coefficients including zero to a table indexed by cost and residue.
For each positive cost take half the total at the three residues by
negation symmetry. These counts must match the first traversal. Both
winding magnitudes use the [proved sine intervals](single-common59.py)
and discard a vector only when a discriminant has negative upper
bound. Repeating the calculation at magnitude ten gives exactly the
same two vectors as before.

| Squared length | Lists at magnitude eight | Passing the discriminants |
|---:|---:|---:|
| 1 | 1 | 1 |
| 2 | 28 | 23 |
| 3 | 756 | 17 |
| 4 | 9,829 | 1 |
| 5 | 96,544 | 0 |
| 6 | 773,948 | 0 |
| 7 | 5,118,824 | 0 |
| 8 | 28,423,648 | 0 |
| 9 | 135,000,489 | 0 |
| Total | 169,424,067 | 42 |

All 42 lists allow a shared set $E$ of size $e=20$ at this stage.
Ten have zero residue so also permit $e=19$.

## From upper bounds to integer counts

Put $c_j=|E\cap(E+j)|$. Thus $c_0=e$, $c_j=c_{-j}$ and
$\sum_{j=1}^{29} c_j=\binom e2$. The cyclic matrix with entries
$c_{i-j}$ has eigenvalues $A_k=|E(z^k)|^2$. For $T=10^5$ take
$u_0=Te^2$. For each $1\le k\le29$, round the earlier upper bound
on $TA_k$ **up** to an integer $u_k=u_{59-k}$. In detail, use lower
bounds for $|b|$ and $u=\sin\theta$ in the discriminant, an upper bound
for $u$ in the denominator of $3+(b/u)^2$, and an outward integer
square root. This gives $0<u_k\le27T$.

The symmetric matrix with entries $y_{i-j}-T c_{i-j}$ is positive
semidefinite, where
\[
 y_j=\left(u_0+2\sum_{k=1}^{29}u_k\cos(2\pi jk/59)\right)/59.
\]
Indeed its eigenvalues $u_k-TA_k$ are nonnegative. An integer
approximation gives a strictly positive definite matrix as follows.

* Replace each cosine by $1-2\sin^2(2\pi\cdot30jk/59)$ using the
  tabulated sine. Twice 30 is one modulo 59. Since both sine values
  have absolute value at most one, the cosine error is at most
  $8/10^8$.
* For $j\ne0$ floor the resulting approximation to $y_j$ to give
  $q_j$. Then $|q_j-y_j|<1+27T\cdot8/10^8<2$.
  Set $q_0=\lfloor y_0\rfloor+118$ using the exact sum.
  The correction matrix has diagonal greater than 117 and sum of
  absolute off-diagonal entries less than 116 in each row. It is
  strictly positive definite.

Thus $r_j=q_j-Tc_j$ must be the initial entries of a positive definite
symmetric Toeplitz matrix. Starting at $r_0>0$, try each integer
$0\le c_j\le e$ with $|r_j|<r_0$. After each choice the leading
determinant of order $j+1$ must be positive. Compute it by extending
the fraction-free elimination of the previous principal block. The
checker verifies each exact division. A second implementation tries
every integer from zero to $e$ and checks the same depth counts by
the Levinson recursion with integer numerators.

Of 52 cases, 41 have positive initial diagonal. Across depths zero
through 29 the two calculations each find 2,646 passing prefixes.
Only one reaches depth 29. It has $v_3=1$ as its sole nonzero entry,
$e=20$, and counts

~~~text
7 3 7 4 7 8 7 6 7 6 7 7 7 6 7 7 7 6 7 7 7 6 7 6 7 6 7 6 7
~~~

They sum to 189. A set of size 20 needs 190. This excludes the last
case.

~~~sh
set -eu
D=$(mktemp -d)
c++ -std=c++17 -O3 single-common-threshold.cpp -o "$D/threshold"
python3 -IB single-common-eight59.py "$D/threshold"
~~~
