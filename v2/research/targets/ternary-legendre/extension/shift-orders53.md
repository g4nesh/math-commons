# When can a convolution power use only two values?

For a word $X$ of a ternary Legendre pair reduce the three letters
to the nonzero elements of $\mathbb F_4$ and raise $X$ to a positive
integer power $k$ by cyclic convolution. Count zero as a coefficient
value if it occurs.

* **At 53 the coefficients take at least three values for every
  $k\le8064$ and every prime-power exponent.**
* **At 59 each power through $k=232$ uses at least three values.**
  When the windings are all even, a power using fewer than three
  values requires $3033169\mid k$. The [order-233 search](shift-order233.md)
  treats the next exponent without a shift.

With a shift allowed, no primitive match of the word and its coefficient conjugate is possible for $1\le k<785$ at 53. The only orders below 785 modulo phase and shift are $1,5,157$, now excluded.

A [comparison across the rows](power-orders.md) relates the first such exponents to the number of color masks with equal overlap parities. If the fifth power of the reduced autocorrelation is binary at 53, the lower bound on the first exponent rises to 13,655.

## Testing the number of values

Use the two [primitive evaluations](shift-ratio.md#primitive-evaluations)
$X_+,X_-$ and their ratio $T=X_-/X_+$. Both evaluations are nonzero.
The map $x\mapsto\bar x+\lambda x=x^2+\lambda x$ on $\mathbb F_4$
is binary linear with kernel $\{0,\lambda\}$ for $\lambda\ne0$.
Its fibers each have size two. A list using at most two distinct
values lies in one fiber for some $\lambda$, by taking the difference
of the values if there are two.

Apply this to the coefficients of $X^k$. The test is whether
$\overline{X^k}+\lambda X^k$ is constant **as a coefficient list**,
that is, a scalar multiple of $J=1+Z+\cdots+Z^{p-1}$. Equivalently it
vanishes on both primitive factors. With $\lambda$ represented by
$\rho^i$ on the first factor, this asks that $T^k=\rho^i$ and
$T^{-k}=\rho^{-i}$, two equivalent conditions. In particular the
first power using at most two values is exactly the order of $T$
modulo the phases. No shift is allowed. At 59 the claims follow
from the [stronger test allowing shifts](shift-ratio.md). In
particular, order 59 modulo phase would already be trivial modulo
phase and shift.

At 53 the group modulo phase has order
\[
            5\cdot53\cdot157\cdot1613\cdot2731\cdot8191.
\]
Its divisors below 8065 are $1,5,53,157,265,785,1613,2731$.
Of these
$1,5,53,265$ were [excluded together](shift-ratio.md#five-ratios-at-53)
since they give order dividing five modulo phase and shift.

## Enumerating orders 157, 785 and 1613

For $d=157,785,1613$, write $s=0$ to test order exactly $d$ modulo
phase. The case $d=157,s=1$ tests order exactly 157 modulo
phase and shift when the shift part is nontrivial. Indeed rotating
the alphabet removes the phase and simultaneous doubling of sites
and coefficient conjugation squares $T$. Since 2 is primitive
modulo 53, this makes a nontrivial shift equal to $Z$. Thus write
\[
  T=Z^s g_d^j,\qquad
  g_d=(1+Z+Z^3)^{(2^{52}-1)/d},\qquad \gcd(j,d)=1.
\]
The [checker](shift-orders53.py) verifies the three generator orders.
When $s=0$ take the smallest exponent in each doubling orbit. All
these orbits have size 52. When $s=1$ keep all 156 exponents.
The order of $T$ modulo phase in that last case is $53\cdot157$.

Use the [period-53 ratio reduction](shift-ratio.md#five-ratios-at-53).
In every case $TT^*=1$, so $z=\rho+(1+T)^{-1}$ satisfies
$z+z^*=1$. Winding parity forces the first mask $A$ to be
deficient. The even lift of $z$ gives the second mask by binary
convolution with $A$. Its 26 bits select one from each opposite
pair of sites since $z+z^*=1$ lifts to $J+1$.

## Coverage

Cases are in the order of the table and then by increasing $j$.
The [records](shift-orders53.json.gz) use zero-based indices and
include $(d,s,j)$, the lift of $z$, counts and raw blocks. Each
case covers 609,599,676,595 translation classes of 17-sets before
disjointness. Two cuts of the [scanner](shift-ratio.cpp) must agree
on the disjoint count, balanced count, checksum, rejection counts
and every row at the relaxed bound of 120. The final column counts
rows meeting the necessary power ceiling of 108.

| $d$ | $s$ | Cases | Disjoint | Balanced | At most 120 | At most 108 |
|---:|---:|---:|---:|---:|---:|---:|
| 157 | 0 | 3 of 3 | 27,930,313 | 7,389,643 | 104 | 0 |
| 785 | 0 | 12 of 12 | 111,699,655 | 29,562,501 | 486 | 12 |
| 157 | 1 | 156 of 156 | 1,451,312,074 | 383,975,678 | 6,528 | 62 |
| 1613 | 0 | 31 of 31 | 288,519,420 | 76,357,712 | 1,298 | 8 |

For every row at or below 108 the checker computes the required norm of a mate. The [norm certificates](shift-ratio.md#excluding-the-rows-below-the-ceiling) exclude all of these rows. Counting distinct norms gives 29 by the coprime divisor test, 1 by the quadratic norm test, 11 by the simultaneous projections.

For example $d=785,s=0,j=3$ gives the balanced masks
$637785749784243$ and $5639572514965580$ with peak between
$106.5573974$ and $106.5573976$. The complementary norm is
divisible by $14297998679$ exactly once. This prime is $-1$
modulo 159. Its coprimality to the complementary factor and its
residue suffice for exclusion, so the checker needs no primality
assumption.

For $d=785,s=0,j=19$, one of the norms has the factorization
\[
  n=4642483\cdot133690823683050197569684041581986814493109833860653.
\]
Both primes are 1 modulo 159. The [quadratic projection](fixed-row-mates.md)
of the normalized mate to $\mathbb Q(\sqrt{-159})$ would be an integer
of norm $n$, since this is the relative norm of an algebraic integer
of absolute norm $n$. Thus $x^2+159y^2=4n$ for integers $x,y$ of
equal parity. Modulo each prime $q\mid n$ we need $x+ry=0$ for one
of the two roots $r$ of $-159$.

The [lattice check](quadratic-norm.py) combines the roots by CRT,
takes an odd representative $r$ and uses the basis $(2n,0),(-r,1)$.
It checks determinant $2n$, parity and the congruences after reduction
for the inner product weighted by $1,159$. The reduced basis $u,v$
satisfies $\|u\|^2\le\|v\|^2$ and $2|\langle u,v\rangle|\le\|u\|^2$.
Thus $\|iu+jv\|^2\ge(i^2-|ij|+j^2)\|u\|^2$, so $u$ is shortest.
All four choices here give $\|u\|^2/(4n)=6$, excluding a mate.
The checker verifies primality recursively using the supplied
factorizations of $q-1$ and elements of order $q-1$.

Some exclusions require keeping the **same choice above each prime**
in both the [Eisenstein and quadratic projections](fixed-row-mates.md).
For the joint records the norm is square-free with each prime
$q\equiv1\bmod159$. Fix roots $w,z$ of orders 3 and 53 modulo $q$.
The checker finds the unique $k$ where the power of the given row
evaluated at $(\omega,\zeta)=(w,z^k)$ equals 108 modulo $q$.
The normalized mate above $q$ has to vanish at this pair or its
inverse. Its projections must use the corresponding Eisenstein
prime at $w$ and the root
\[
         r=(1+2w)\sum_{i=1}^{52}(i/53) z^{ki}
\]
of $-159$ modulo $q$, where $(i/53)$ denotes the Legendre symbol.
The inverse choice conjugates the Eisenstein prime and negates $r$.

The checker multiplies the Eisenstein generators and tries all six
units. A generator has to reduce to $-\omega$ modulo 53 and to the
resultant of the signed digits of the given row against $\Phi_{53}$
modulo $1-\omega$. For the second condition the opposite signed
products for the two rows add to zero modulo 3. Taking all 26
opposite pairs cancels the signs. Simultaneously, the roots must
give a shortest squared length of $4n$ in the lattice above.

For example, at $d=157,s=1,j=8$, take masks $2974806013995$
and $2467351458874500$. The norm is the product of
$335173$, $427646016158061073067953$ and $1556194642100904112139774191$.
Of eight choices, two pass both Eisenstein residues. Two pass the
quadratic test on its own. The two sets are disjoint.

## Restrictions beyond the first exponents

At period 53 a match allowing shifts requires $k$ to be divisible
by at least one of
\[
                785,\qquad1613,\qquad2731,\qquad8191 .
\]
Without shifts, **at least two distinct primes divide the first
exponent that uses fewer than three values**. More precisely, any
such exponent $k$ is a multiple of at least one of
\[
\begin{gathered}
41605,\quad 1613a \quad(a=5,53,157),\\
bc\quad (b=5,53,157,1613,\quad c=2731,8191).
\end{gathered}
\]
The smallest number here is $5\cdot1613=8065$. In particular every
prime-power exponent uses at least three values.

Indeed, let $d$ be the order modulo phase. The order modulo phase
and shift is $d/\gcd(d,53)$, since shifts give the unique subgroup
of order 53 in the cyclic group modulo phase. The exclusions at
orders 1, 5 and 157 in this latter group imply the condition with
shifts. Exact order 1613 modulo phase and shift may still arise
from $d=53\cdot1613$.

Without shifts we need $d\mid k$. The group order is square-free.
If $d$ divides $2731\cdot8191$, then $T^{3d}=1$ and
$2^{26}-1=3\cdot2731\cdot8191$ put $T$ in $\mathbb F_{2^{26}}$.
So $z=\rho+(1+T)^{-1}$ belongs to the same field, contradicting the
[degree-52 condition](color-ratio53.md). Hence a factor 2731 or
8191 in $d$ requires another factor among $5,53,157,1613$.
If neither occurs but $1613\mid d$, the order-1613 calculation
forces at least one further factor. Otherwise $d$ divides
$5\cdot53\cdot157=41605$ and every proper divisor has been
excluded. These are necessary divisibility conditions only.

## Replay

The first command checks the stored records. The second run
includes fresh enumeration and compares the output with those
records. Add `-mbmi2 -mpopcnt -mavx512f` to compile the vector path on a supporting CPU.

~~~sh
set -eu
python3 -IB shift-orders53.py --end 202 --compare shift-orders53.json.gz
D=$(mktemp -d)
c++ -std=c++17 -O3 -DPERIOD53 -DORDER_LIST shift-ratio.cpp -o "$D/scan"
python3 -IB shift-orders53.py --binary "$D/scan" --controls --end 202 \
    --work "$D/records" --compare shift-orders53.json.gz
~~~
