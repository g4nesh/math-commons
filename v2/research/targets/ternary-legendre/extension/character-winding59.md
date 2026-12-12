# A quadratic-character winding at 59

In the [rank-30 case](power-relations59.md) the winding is twice
the quadratic character $\chi$ up to sign. This calculation gives
restrictions on the agreements in each row. For $s\ne0$ let
\[
     a_s=(M_s-19)/2,\qquad a_0=0,\qquad Q=\sum_{s=1}^{29}a_s^2 .
\]
Then **$Q\in\{6,8\}$**. All nonzero-lag
agreements lie in **$\{17,19,21\}$**. Of the 29 lag pairs
exactly $Q/2$ have 17 agreements, $Q/2$ have 21 and the rest
have 19.

The fourth moment and large-deviation test below first give
$Q\le20$ and $|a_s|\le2$. The [frequency signs](character-signs59.md)
give $Q\le16$, then the [doubled-deviation test](character-double59.md)
including the [sparse tests](character-sparse59.md) gives $|a_s|\le1$.
The tests at [two](#the-fourteen-cases-at-q2) and
[four](character-four59.md) exceptional sites yield the lower bound.
The [unit-deviation test](character-unit59.md) excludes $Q=16$,
and [direct support enumeration](character-sites59.md) excludes
$Q=12$ and $Q=14$.
At $Q=10$ the [short support census](character-small59.md) rules
out all 1,339 orbits left by the spectral bound. The rank-30 case
is open at $Q=6$ and $Q=8$.

## Power and fourth moment

Even windings imply odd agreement counts, so $a_s$ is integral.
The list is symmetric with sum zero, and the other row has list
$-a$. The sum on the first 29 sites is zero by symmetry, so $Q$
is even. It is positive by the [constant agreement exclusion](affine59-search.md).
If every $a_s$ were even, the directed counts
$19+2a_s,20-a_s+3\chi(s),20-a_s-3\chi(s)$ would all be odd,
contradicting the [identity exclusion](unit-spectrum59.md).

Put $A(Z)=\sum_s a_sZ^s$ and take $\zeta$ of order 59. The
[lag identity](power-relations59.md#multiplicative-convolution-of-the-lag-lists)
and the quadratic Gauss sum make the two opposite powers divided
by three
\[
                20+A(\zeta^k)\ \pm\sqrt{177}.
\]
Both lie between 0 and 40, so $|A(\zeta^k)|\le c=20-\sqrt{177}$.
This also holds at zero frequency. For the cyclic convolution
$b=a*a$ we have $b_0=2Q$ and $\sum b_s=0$. By integrality and
Parseval,
\[
 (2Q)^2+2Q\le\sum_s b_s^2
      =\frac1{59}\sum_k A(\zeta^k)^4\le 2Q c^2 .
\]
Indeed $\sum_{s\ne0}b_s^2\ge\sum_{s\ne0}|b_s|\ge b_0$.
As $c^2<45$, even $Q$ is at most 20. The
[frequency sign enumeration](character-signs59.md) excludes 18 and 20
after applying the bound on the individual entries below.

## The fourteen cases at $Q=2$

There is exactly one $+1$ and one $-1$ among the 29 entries.
Work modulo sign on the sites. Dilation puts the first entry at
1, leaving the other at $2^j$. Swapping the rows and dilating again
negates $j$ modulo 29, so take $1\le j\le14$. Either sign of the
list must occur in a pair. For the single-row test we can conjugate
the letters to choose $D=2\chi$ without changing the agreements.

The [certificate file](character-winding59.json) specifies one
impossible sign for each $j$. Rotate its alphabet so 1 is deficient.
Take masks $F,G$ of the two other letters $\omega,\omega^2$ and set
\[
 L=\mathbb Q(\zeta,\omega),\quad V=F(\zeta)+(1+\omega)G(\zeta),\quad
 \tau=\sum_{s=1}^{58}\chi(s)\zeta^s,\quad \tau^2=-59.
\]
Writing a bar for complex conjugation,
\[
          V\bar V=20+A(\zeta)+(1+2\omega)\tau .
\]
Indeed the row value is $(\omega-1)V$ at $\zeta$. Thus $n=N_{L/\mathbb Q}V$
is the product of the 58 nonprincipal powers divided by $3^{58}$.
The [checker](character-winding59.py) computes this integer from the
directed counts by [Newton identities](power-conjugates.py).

For **11 cases** a divisor $d\mid n$ is coprime to $177$ and $n/d$
but is not 1 modulo 177. This contradicts the
[residue degree test](reciprocal59-norm.md#two-filters-on-each-class).
For the other three cases $n$ is square-free with every prime factor
$q$ congruent to 1 modulo 177.

## Keeping the same prime choices in two fields

At each such $q$ fix roots $w,z$ of orders 3 and 59 modulo $q$.
Exactly one $k\ne0$ gives
\[
      20+A(z^k)+(1+2w)\chi(k)\sum_s\chi(s)z^s=0\pmod q,
\]
where the Gauss sum runs over nonzero sites. The checker verifies
uniqueness and the square of the sum. The prime of $V$ above $q$
must evaluate $(\omega,\zeta)$ at $(w,z^k)$ or its inverse. These
are all the possibilities since $V\bar V$ vanishes at the prime
and $q$ occurs just once in $n$. Keep this choice consistent in the
two projections below.

1. The relative norm $\alpha$ of $V$ to $\mathbb Q(\omega)$ has
   absolute norm $n$. For each prime take an Eisenstein generator
   $x+y\omega$ with $x^2-xy+y^2=q$ vanishing at $w$, or its conjugate
   for the inverse choice. Multiply and allow the six units.
   Reducing at $\zeta=1$ requires
   $\alpha\equiv(20(2+\omega))^{58}=-\omega\bmod59$.
   Also reduce modulo $1-\omega$. The conjugates with exponents
   $k,-k$ now multiply to $20+A(\zeta^k)$, since $\omega$ and
   $\bar\omega$ both reduce to 1. Therefore
   \[
          \alpha\equiv\prod_{k=1}^{29}(20+A(\zeta^k))\pmod{1-\omega}.
   \]
   The right side is computed modulo 3 and $1+Z+\cdots+Z^{58}$,
   and checked to be a scalar.
2. The relative norm to $\mathbb Q(\sqrt{-59})$ must be
   $(x+y\tau)/2$ with $x,y$ integers of equal parity and
   $x^2+59y^2=4n$. Combine the chosen values of $\tau$ modulo
   the primes by CRT to give $r\bmod n$. For the first choice
   the value is $\chi(k)\sum_s\chi(s)z^s$, and the inverse choice
   negates it. Necessarily $x+ry=0\bmod n$. With $r$ odd a basis
   of this lattice is $(2n,0),(-r,1)$. Use the inner product
   weighted by $1,59$. The checker reduces to a basis $u,v$ with
   $\|u\|^2\le\|v\|^2$ and $2|\langle u,v\rangle|\le\|u\|^2$,
   verifying the congruences and determinant $2n$. Thus $u$ is
   shortest since $i^2-|ij|+j^2\ge1$ for $(i,j)\ne(0,0)$.
   Every squared length is divisible by $4n$. A shortest length
   squared greater than $4n$ excludes the choice.

| $j$ | Sign on site 1 | After reduction at 59 | Also at 3 | Also the lattice test |
|---:|---:|---:|---:|---:|
| 1 | $-1$ | 4 | 2 | 0 |
| 5 | $+1$ | 2 | 2 | 0 |
| 13 | $+1$ | 4 | 0 | 0 |

This excludes $Q=2$. The checker uses Python 3.12 and
`python-flint==0.9.0` for primality proofs. Run
`python3 -IB character-winding59.py`.

## Large entries

Suppose that a lag has $|a_s|\ge3$. Exchange rows if needed and
dilate to put a positive value $m$ at site 1. Since $Q\le20$ we have
$m=3$ or $4$. On sites 2 through 29 write the positive and negative
parts as two multisets $U,V$ of sizes $t,t+m$. Their supports are
disjoint and their squared multiplicities sum to at most $20-m^2$.
In particular $2t+m\le20-m^2$, so $t\le4$ and the total absolute
mass including site 1 is at most 14. This leaves **8,766,417,079**
patterns. We allow repeated sites within each multiset.

The [scanner](character-extremes59.cpp) groups the multisets by size
and squared multiplicity sum. At scale $g=8$ and again at 16 it rounds
\[
     w_{ki}=\operatorname{round}(g\,\epsilon_k\,2\cos(2\pi ki/59)),
  \qquad \epsilon_k=\begin{cases}1&k\le14,\\-1&15\le k\le29.\end{cases}
\]
The [rational enclosures](one-split-spectrum.py) give the
cosine weights $2\cos(2\pi ki/59)$ scaled by $S=2^{36}$ with error
below 1. The scanner checks that the enclosures avoid all rounding
ties at $g$. Since $c<6.7$, each frequency requires
\[
   \sum_{i\in U} w_{ki}\le
   \lfloor 6.7g+(2t+2m)/2\rfloor-mw_{k1}+\sum_{i\in V} w_{ki}.
\]
This uses one side of the bound, with half a unit of rounding error
per occurrence. For fixed $V$, intersect the bit sets of all $U$
meeting these thresholds and remove those meeting the support of $V$.
Six candidates pass at scale 8, two at scale 16. For each, check the
absolute value at all frequencies on the $S$ grid, allowing
$\lfloor 6.7S\rfloor+14$. None passes.

The [records](character-extremes59.json) give $m$, size and square
sum for each multiset, both list lengths, the disjoint count, then
the two pass counts at each scale. The [checker](character-extremes59.py)
counts by assigning signed multiplicities one site at a time.
As a positive control restrict to sites 1 through 13 and use a bound
of 12. Direct enumeration and both scans agree on the same 75,685
survivors among 318,715 patterns.

~~~sh
set -eu
D=$(mktemp -d)
c++ -O3 -std=c++17 character-extremes59.cpp -o "$D/test"
python3 -IB character-extremes59.py "$D/test" --controls
~~~
