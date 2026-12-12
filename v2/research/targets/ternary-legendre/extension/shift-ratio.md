# Comparing a word with its own coefficient conjugate

At period **53**, for either word $X$ of a ternary Legendre pair and
any $1\le k<785$, the equality
\[
            \overline X^{\,k}=\lambda Z^s X^k
\]
is impossible at either primitive factor over the four-element field.
Powers denote cyclic convolution. The bar conjugates coefficients only,
$\lambda$ is a nonzero phase and $s$ is arbitrary. For each such $k$
all 159 differences have circulant rank at least 52 over that field. The
[earlier alignment argument](even-windings53.md#consequences-over-the-four-element-field)
compares the two different words.

At period **59**, the same conclusion holds for **$1\le k<233$**,
with 177 differences and rank at least 58. When the windings are
all even the criterion is exact. A match at a primitive factor
occurs precisely for multiples of **3,033,169**.

There is also a restriction on comparisons between the two rows
at 59. Fix $X$ and consider $Y$ and its coefficient conjugate
$\overline Y$, with no reversal. For each $k$ in the stated range,
at most **one** of these orientations has any primitive match
of $k$th powers with $X$ up to phase and shift. In particular the
[exceptional alignments](primitive-zero-alignments59.md) for $k=1$
cannot occur in both orientations. Conjugating a single word need
not preserve the pair condition.

Without a shift the test characterizes convolution powers with at most two coefficient values. The [order calculation](shift-orders53.md) rules this out at 53 through exponent 8064 and at every prime-power exponent.

## Primitive evaluations

For $p=53$ or 59 use $K=\mathbb F_2[Z]/(1+Z+\cdots+Z^{p-1})$
and fix a nontrivial cube root $\rho$ in $K$. This is a field
because 2 is primitive modulo $p$. Use $A,B$ for the binary masks
of $1,\omega$. On the primitive part the phase polynomial becomes
$X=B+\omega A$. Its two evaluations, representing the two factors
by sending $\omega$ to $\rho,\rho^2$, are
\[
          X_+=B+\rho A,\qquad X_-=B+\rho^2 A.
\]
Both are nonzero by the [period-53](even-windings53.md) and
[period-59](singular59-census.md) results. Conjugation interchanges
the evaluations. Thus for $k=1$ the test is whether
$T=X_-/X_+\in\langle \rho,Z\rangle$, since the reverse comparison
tests the reciprocal. A pure cube root is impossible. For $T=1$
the mask $A$ would vanish, and the other two cube roots would force
$B$ or the third mask to vanish. A nonempty proper mask is nonzero
in $K$.

A phase rotation multiplies $T$ by $\rho$ or $\rho^2$.
Dilating the sites by 2 and conjugating the coefficients together
square $T$. These operations preserve the largest Fourier power
of the word. Hence for $k=1$ we can make the shift 1 and write
\[
             T=\rho^j Z,\qquad z=B/A=\rho+(1+T)^{-1}.
\]
The pair equations bound every nonprincipal Fourier power by
$2(p+1)$. The screen applies this necessary condition to each
individual word.

### Five ratios at 53

More generally a match of the $k$th powers requires
$T^k\in\langle\rho,Z\rangle$. At 53 the group modulo scalars and
shifts has order
\[
        \frac{2^{52}-1}{3\cdot53}=5\cdot157\cdot1613\cdot2731\cdot8191 .
\]
For $1\le k<157$ it suffices to exclude $T^5$ in that subgroup.
The only other possible order below 785 is 157. The
[order-157 computation](shift-orders53.md#enumerating-orders-157-785-and-1613)
excludes both trivial and nontrivial shift in that case.

For the orders dividing five, rotate the letters to remove the
scalar from $T^5$. Then $T$ is a
shift times a fifth root of unity. A trivial shift puts $T$, hence
$z$, in the field of order 16, impossible by the
[degree-52 result](color-ratio53.md). Normalize the shift to 1
by simultaneous dilation and conjugation as above. Use
\[
             T=Z u^j,\qquad u=(1+Z+Z^3)^{(2^{52}-1)/5},
             \qquad 0\le j\le4 .
\]
This $u$ has order five. Reversal takes $T$ to $1/T$ and fixes $\rho$ at
this period. Consequently $z+z^*=1$ and the binary winding mask
$D=A^*B+AB^*$ agrees with $A^*A$ on the primitive part.
If $A$ had weight 18, equality would hold also at the principal
component. Summing over undirected nonzero lags gives even parity
for $D$ by [the parity identity](skew-lags.md), but
$\binom{18}2$ is odd. Thus $A$ must be the deficient mask.

Choose $\rho=3697175711994157$ in the representation of degree
below 52, where bit $i$ denotes $Z^i$. Use the following even lifts of $z$ in order of increasing $j$.

~~~text
6887180205622392  1183040520326390  8981981161183744
3350153753536010  2526864980240442
~~~

Since $B$ has size 18, it equals the binary cyclic product of the
chosen lift and $A$. We need only find
17-sets $A$ for which the product has weight 18 and is disjoint
from $A$.

### Three ratios at 59

The group modulo phase and shift now has order
\[
        \frac{2^{58}-1}{3\cdot59}=233\cdot1103\cdot2089\cdot3033169.
\]
For $1\le k<233$ a match requires $T$ itself in the subgroup.
Rotate the alphabet to put the deficient mask at $A$. Normalize
the nonzero shift, leaving three choices $T=Z\rho^j$, $0\le j<3$.
Now reversal sends both $T$ and $\rho$ to their inverses, so
$z=z^*$. With $\rho=420134283961986372$ use the following even
lifts in order.

~~~text
539929810981275630  385659912259913130  128469691799003448
~~~

Here $A$ has size 19 and $B$ is again the cyclic product, now
of weight 20. In both periods the even lift enforces the correct
principal component as well as the prescribed primitive value.

In fact $z=z^*$ is equivalent to both $TT^*=1$ and
[all windings even](color-ratio53.md). The norm-one group modulo
phase and shift has prime order $(2^{29}+1)/177=3033169$. Once
the identity class is excluded every remaining $T$ in that group
has precisely this order. This ratio of evaluations is distinct
from the [common phase of masks](even-phase59.md).

To see the cross-row consequence, work modulo the same phase and
shift subgroup. Each of the two lists
\[
              (X_+^k,X_-^k),\qquad (Y_+^k,Y_-^k)
\]
has distinct entries in the quotient. A same-sign equality and an
opposite-sign equality would share one endpoint, repeating an
entry of the other list. For $k=1$ this allows at most two
comparisons even when both orientations are tested.

## One representative per translation

Write $w=\lfloor p/3\rfloor$. Translate the $w$-set $A$ to make
every nonempty proper prefix of its indicator have more than its
mean number of ones. Indeed, give each 1 a step $p-w$ and each 0
a step $-w$. The $p$ partial sums before the successive steps are
distinct modulo $p$, since $w$ is invertible. The unique rotation
after the smallest partial sum has the required property.

The [scanner](shift-ratio.cpp) splits the indicator into a head of
length $h$, a middle, and a tail of length $r$. For a fixed
head weight $m$, list the admissible heads. The middle must pass
the prefix test starting at height $pm-wh$. In the tail, viewed
backwards, require fewer ones than the mean at every step. This
is exactly the remaining prefix condition because the sum of all
steps is zero. Match the middle and tail weights to give total
weight $w$.

The required mask $B$ is linear in the three pieces of $A$.
On selected occupied sites of the head, the tail product must
equal the XOR of the head and middle products so that $B$ vanishes
there. Bucket tails by this projection and visit only the required
bucket. Test disjointness on **all** sites and the exact weight of
$B$. The [checker](shift-ratio.py) counts paths independently by
length and weight. For each of two cuts the counts before projection
must add to $\binom{p}{w}/p$. The cuts must agree on all disjoint and
balanced counts, a checksum, the numbers rejected at each frequency
and the full list of retained mask pairs.

## Power bounds and coverage

Following the [two grid bounds](even-phase59.md#two-power-calculations),
the program first screens at $2(p+1)+12$ to keep some positive
controls. Both lengths use grid scale $2^{36}$ and vector error
below 78 grid units. The checker independently evaluates every
retained word by counting the digit differences at each undirected
lag. The resulting power error is at most $\binom p2/2^{36}$.

At 53 use cuts $(h,r)=(16,22),(17,22)$, each accounting for
609,599,676,595 masks per ratio. At 59 use $(18,24),(17,24)$,
each accounting for 23,682,737,320,935 masks per ratio. The
counts below are for one cut. Disjoint counts precede the weight
test on $B$. The last two columns count balanced words at the
relaxed and necessary ceilings, respectively.

| Period | Case $j$ | Disjoint | Balanced | At most $2(p+1)+12$ | At most $2(p+1)$ |
|---:|---:|---:|---:|---:|---:|
| 53 | 0 | 9,305,371 | 2,461,023 | 42 | 0 |
| 53 | 1 | 9,303,172 | 2,459,132 | 44 | 0 |
| 53 | 2 | 9,299,771 | 2,461,185 | 56 | 2 |
| 53 | 3 | 9,315,906 | 2,463,542 | 40 | 0 |
| 53 | 4 | 9,303,321 | 2,461,695 | 42 | 2 |
| 59 | 0 | 90,753,146 | 22,714,773 | 98 | 2 |
| 59 | 1 | 90,031,452 | 22,563,815 | 77 | 0 |
| 59 | 2 | 90,686,164 | 22,722,672 | 64 | 1 |

The [53 records](shift-ratio53.json) and [59 records](shift-ratio59.json)
give every block, including both masks for every word retained
by the relaxed test. The peak intervals below use the independent
lag calculation.

| Period | Case $j$ | $A$ | $B$ | Peak in units of $10^{-7}$ | Peak frequency |
|---:|---:|---:|---:|---:|---:|
| 53 | 2 | 81913753603365 | 1742976699093018 | [1056398915, 1056398916] | 13 |
| 53 | 2 | 140782856645757 | 7121610041512194 | [1056398915, 1056398916] | 13 |
| 53 | 4 | 23375898506809 | 3844597521842368 | [1060309527, 1060309528] | 2 |
| 53 | 4 | 70730234482231 | 8484010030575688 | [1060309527, 1060309528] | 2 |
| 59 | 0 | 215920355420459 | 331641921455916752 | [1193393804, 1193393806] | 17 |
| 59 | 0 | 1977072232338101 | 40613057627515912 | [1193393804, 1193393806] | 42 |
| 59 | 2 | 7389837786374539 | 378364181957090884 | [1171478108, 1171478110] | 9 |

## Excluding the rows below the ceiling

For a prospective mate, write $F,G$ for its masks of $\omega$
and $\omega^2$ after rotating to make 1 deficient. At a primitive
$p$th root $\zeta$ the mate has value $(\omega-1)V$ with
$V=F(\zeta)+(1+\omega)G(\zeta)$. Put $L=\mathbb Q(\zeta,\omega)$
and let $L^+$ be its maximal real subfield. With complex conjugation
denoted here by $c$, a pair forces
\[
      h=(2(p+1)-|X(\zeta)|^2)/3=V c(V),\qquad
      n=N_{L^+/\mathbb Q}(h)=N_{L/\mathbb Q}(V).
\]
For the first norm use the $p-1$ embeddings varying $\zeta$ while
fixing $\omega$. The [Newton sums](power-conjugates.py) give the
monic polynomial of the powers with multiplicity. Evaluate it at
$2(p+1)$ and divide by $3^{p-1}$ to get $n$ exactly.

* At 53 the two words in case 2 are exchanged by the reflection
  $i\mapsto21-i$ together with coefficient conjugation. For both,
  $124337$ divides $n$ and is coprime to the complementary factor.
  This is impossible since $124337\equiv-1\bmod159$. Indeed for
  each prime $q\nmid3p$ the residue degree in $L$ is the order
  of $q$ modulo $3p$ and must divide $v_q(n)$. Every divisor
  coprime to both $3p$ and its complementary factor must be
  $1\bmod3p$.
* At 53 the two words in case 4 are exchanged by $i\mapsto14-i$
  together with coefficient conjugation. The same divisor test
  applies to $317\equiv-1\bmod159$ in place of $124337$.
* At 59 the two words in case 0 are reflections about $i\mapsto20-i$.
  Use the [Eisenstein norm test](fixed-row-mates.md#unrestricted-mate-norm).
  The relative norm $b=N_{L/\mathbb Q(\omega)}(V)$ has absolute
  norm $n$. Reducing at $\zeta=1$ gives
  \[
            b\equiv (20(2+\omega))^{58}=-\omega\pmod{59}.
  \]
  The last equality follows by Frobenius at 59. Each rational
  prime $q$ in this $n$ splits as the product of $x+y\omega$
  and its conjugate. The checker proves primality by recursively
  certifying an element of order $q-1$ modulo $q$, and checks
  $x^2-xy+y^2=q$. By unique factorization the possible $b$ reduce
  to the products of either choice for each prime, times any of
  the six units. None of the 24 residues is $-\omega$.
* At 59 the word below the ceiling in case 2 is fixed by $i\mapsto21-i$.
  Its autocorrelations are real, so $h$ lies in the index-two
  subfield $\mathbb Q(\zeta+\zeta^{-1})$ of $L^+$. Here
  $q=2477\equiv-1\bmod177$ is prime and $v_q(n)=2$. This prime
  splits completely in $L^+$ and is inert in $L/L^+$ at each
  place, since its Frobenius is complex conjugation. Hence every
  valuation of $h=Vc(V)$ above $q$ must be even. The valuations
  also occur in equal pairs by restriction to the index-two
  subfield, so $v_q(n)$ must be a multiple of four.

The [53 certificates](shift-ratio53-mates.json) and
[59 certificates](shift-ratio59-mates.json) are indexed by $n$.
Each retained row below the ceiling needs a certificate, and the
checker requires every certificate to be used.

## Replay

The first Python command for each period checks the stored records. Reproducing the
enumeration requires the scanner. The last command reruns all
blocks, comparing existing ones with the new output. Add
`-mbmi2 -mpopcnt -mavx512f` on a supporting CPU for the vector path.

~~~sh
set -eu
D=$(mktemp -d)
for p in 53 59
do
    python3 -IB shift-ratio.py "$p" --compare "shift-ratio$p.json"
    flag=""
    if [ "$p" = 53 ]; then flag=-DPERIOD53; fi
    c++ -O3 -std=c++17 $flag shift-ratio.cpp -o "$D/check"
    python3 -IB shift-ratio.py "$p" --binary "$D/check" --controls \
        --work "$D/blocks$p" --compare "shift-ratio$p.json"
done
~~~
