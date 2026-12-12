# Directed color transitions within a single row at 53 and 59

In either row of a ternary Legendre pair at period $p=3h-1$, fix a
nonzero shift $t$ and any ordered letters $a,b$, possibly equal.
The number of sites $i$ with $x_i=a$ and $x_{i+t}=b$ is **at most
16 at 53 and 18 at 59**. These are upper bounds, with no assertion of
attainment. No quotient assumption or restriction on the other row is
needed. There is also a [general bound for odd
periods](transition-kernel.md) of strictly fewer than $61h/62$ transitions.

For different letters the proof uses only the composition and the
individual Fourier power ceiling. In particular the deficient color
can never translate into a majority color at either of these primes.

## The two tests

For a fixed nonzero shift, let $N_{ab}$ count sites with letter $a$
whose successor has letter $b$ in that stride. A color of size $s$
with $r$ cyclic runs gives $N_{aa}=s-r$. The [single-color
bound](winding-construction.md#complete-single-color-check-up-to-four-runs)
gives at least four runs at both target periods.

For different letters there are two sizes to consider. A count of
$h$ requires two majority masks related by a shift, excluded by the
[odd-order estimate](majority-translation.md). A count of $h-1$ has
only the following possibilities.

1. One mask is deficient. Reading the opposite stride if necessary,
   its translate is contained in a majority mask.
2. Both masks are majority masks. One is a translate of the other
   with a [single replacement](majority-one.md).

Use dilation to make the stride one. For containment, translate
positions to make $p-1$ the extra site. For substitution, make zero
the missing site. In both cases the shared parameter is an independent
set $A$ of $h-1$ sites on the path $0,\ldots,p-3$.

| Case | First mask | Second mask |
|---|---|---|
| Containment | $A$ | $(A+1)\cup\{p-1\}$ |
| Substitution | $A\cup\{p-1\}$ | $(A+1)\cup\{v\}$ |

For containment, $p-1$ lies in the second mask but outside $A+1$, so
neither $p-1$ nor $p-2$ lies in $A$. For substitution the first
mask contains $p-1$ and this rules out $p-2$. In either case
disjointness forbids consecutive sites in $A$. Conversely each
independent set works for containment. For substitution take
$1\le v\le p-2$ outside $A$ and $A+1$.

## Splitting the compressed positions

Write $A=\{j_0<\cdots<j_{h-2}\}$. Subtract the index $i$ from $j_i$
to obtain an arbitrary increasing list in $[0,p-h)$. The
[enumerator](transition.cpp) divides this latter interval at
$b=\lfloor(p-h)/2\rfloor$. For each left size $a$ the two lists have
$\binom b a$ and $\binom{p-h-b}{h-1-a}$ entries. Add the local index
to a chosen position on the left and the local index plus $a$ to
one on the right to recover the physical position. This allows
every combination of left and right entries, with no extra test
at the cut.

The [driver](transition.py) checks the number of combinations
and those with $0\in A$ separately. In increasing lexicographic order
of the left binary vectors, the first $\binom{b-1}a$ omit zero.
This fixes both counts even in a partial block of the left list.
The two problem sizes are
\[
 I=\binom{p-h}{h-1},\qquad
 S=(h-1)I+\binom{p-h-1}{h-2}.
\]

## One necessary test for both cases

Give the two masks values $\omega,\omega^2$ and the complement value
$1$. Put $c=1+\omega=e^{i\pi/3}$ and $z=e^{2\pi i k/p}$ for
$k\ne0$. With $A(z)=\sum_{j\in A} z^j$ put
\[
 B=(1+cz)A(z)+z^{-1}.
\]
The Fourier amplitude divided by $\omega-1$ is $B+(c-1)z^{-1}$
for containment and $B+c z^v$ for substitution. Both corrections
have modulus one. Thus both tests require $|B|\le\sqrt{2h}+1$ at
every nonprincipal frequency.

The first pass uses $(p-1)/2$ frequencies, $k=(p+1)/2,\ldots,p-1$.
Store the contribution from either list, including the anchor
$z^{-1}$ on the left. If any of these frequencies violates the
necessary bound, reject the entire combination. For the remaining
sets evaluate both completions directly, trying each admissible
$v$. Require squared modulus at most $2h$ at all $p-1$ frequencies.
This repeats the substitution test with a different split, a
different first rejection criterion and independent trigonometric
bounds.

## Rounding bounds

The driver rounds each coordinate of $z^j$ and $cz^j$ to a multiple
of $1/Q$ using rational arithmetic. The angle lies between $-\pi$
and $\pi$ after reduction. The identity
$\pi=16\arctan(1/5)-4\arctan(1/239)$ and alternating sums bound the
angle error by $10^{-20}$. The degree-32 Taylor sums have error at
most $4^{33}/33!$. Together these errors are less than $1/(2Q)$
for both $Q=2^{22}$ and $Q=2^{40}$. Including rounding costs less
than $1/Q$ per coordinate per unit term.

The first pass uses $Q=2^{22}$ and truncates the scaled partial sums
toward zero at denominator $D=512$. In units of $1/D$ each coordinate
of their sum is in error by less than $2+39D/Q$. The Euclidean error
is therefore less than three units. Reject only for norm greater
than $\lceil\sqrt{2hD^2}\rceil+D+3$ in those units. At most 39 unit
terms give coordinates of magnitude at most $39D$, fitting signed
16-bit integers. Twice their maximum square fits a signed 32-bit
integer. The optional vector operations add adjacent pairs of
squares with exactly these bounds.

The completion test uses $Q=2^{22}$ without the truncation. It
subtracts $2h/Q$ from each absolute coordinate, clipping at zero,
before testing the squared norm. The scaled sum of squares is at
most $2(40Q)^2$, fitting a signed 64-bit integer. For any survivors
the driver uses the two physical masks directly at $Q=2^{40}$ with
Python integers. An interval straddling the threshold stops the check.

## Results and checks

The first two counts enumerate the normalized containments and
substitutions. The third counts sets $A$ passing the common necessary
test. The last two count completions after all frequencies. The two
scales agree on the final lists.

| Period | Containments | Substitutions | Through first pass | Containments left | Substitutions left |
|---:|---:|---:|---:|---:|---:|
| 5 | 3 | 4 | 3 | 1 | 2 |
| 11 | 35 | 120 | 21 | 2 | 8 |
| 17 | 462 | 2,520 | 104 | 0 | 4 |
| [53](transition-53.json) | 4,537,567,650 | 79,342,611,480 | 5,896 | 0 | 0 |
| [59](transition-59.json) | 68,923,264,410 | 1,343,120,024,400 | 5,401 | 0 | 0 |

For the first three periods the driver enumerates ordinary subsets
without compression, tests disjointness and checks each possible
completion at all frequencies. It requires the same two lists of
passing words. The scalar and vector builds gave identical small
receipts. At the two target periods there are no survivors in either
column, agreeing with the [grid method](majority-one.md) for
substitutions.

The small checks and a full traversal require a C++17 compiler and
Python 3.10 or newer. Use the first loop to check the committed
receipts, including their source and coordinate hashes, counts and
block boundaries. Use the remaining commands to repeat every block
and compare output digests. The optional compiler flag
`-mavx512bw` enables the vector test on supporting hardware.

~~~sh
set -eu
for p in 53 59
do
    python3 -IB transition.py "$p" --compare "transition-$p.json"
done
D=$(mktemp -d)
c++ -std=c++17 -O3 -mpopcnt transition.cpp -o "$D/scan"
for p in 5 11 17
do
    python3 -IB transition.py "$p" --binary "$D/scan" --work "$D/work"
done
for p in 53 59
do
    python3 -IB transition.py "$p" --binary "$D/scan" --work "$D/work" \
        --compare "transition-$p.json"
done
~~~

A block can be resumed using the same working directory and executable.
Only the complete replay tests the output of the enumeration itself.
