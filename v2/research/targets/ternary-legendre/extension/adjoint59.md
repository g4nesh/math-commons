# A row and its conjugate reflection at period 59

Let $X$ be either row of a ternary Legendre pair at 59, reduced
modulo two. Let $X^\dagger$ conjugate coefficients and reverse sites.
There is **no single shift** $j$ for which
\[
                       X^\dagger=\lambda Z^j X
\]
holds at both primitive factors, even with separate nonzero phases
$\lambda$ in $\mathbb F_4$. This leaves open a match at one factor
or two matches with different shifts.

## Reduction to a cube root

Use the [primitive evaluations](shift-ratio.md#primitive-evaluations)
$X_\pm=B+\rho^{\pm1}A$ in $K=\mathbb F_{2^{58}}$, where $A,B$
are the masks of $1,\omega$ and $\rho$ is the nonsquare period
in [the phase calculation](even-phase59.md). Both evaluations
are nonzero. On $K$ write $u^*=u^{2^{29}}$, which reverses $Z$
and squares $\rho$. The two primitive quotients of $X^\dagger$
by $X$ are $P_\pm=X_\pm^*/X_\pm$.

A common shift puts both quotients in $Z^j\langle\rho\rangle$.
Translating by $t$ multiplies each by $Z^{-2t}$. Choose
$2t=j\bmod59$. Rotating the alphabet multiplies the quotients
by inverse cube roots, so we can make them equal.

If both become 1 then $X^\dagger+X$ is a constant list. It must
be zero, since adding a nonzero constant to a word using all three
letters produces a zero. This would give an excluded
[conjugate reflection](conjugate.md). Otherwise dilation of both
words by 2 exchanges and squares the two quotients, so we can
take $P_+=P_-=\rho$.

## Two binary equations

Put $L=\{u:u^*=\rho u\}=\rho\mathbb F_{2^{29}}$. We require
\[
                   A\in L,\qquad B+A^*\in L .
\]
Indeed write $X_+=\rho s$, $X_-=\rho t$ with $s,t$ in the fixed
field. Adding gives $A=\rho(s+t)$ and then $B+A^*=\rho s$.
The calculation is reversible. Coefficient conjugation on both
words swaps the two evaluations and preserves the conditions.
We may therefore take $|B|=20$. If $|A|=19$ we can also keep
the first site outside $A$ out of $B$.

Use the even lifts of $L$ with the [basis](even-phase59.md)
formed by multiplying the 29 opposite site pairs by $\rho$. The
odd lifts are their complements. Dilation by 4 rotates the basis
coordinates. Every first mask of weight 19 or 20 has a full orbit
since the site orbits have sizes 1, 29 and 29. Keep the least rotation.

The [first enumeration](even-phase59.cpp) starts $B$ at the even
lift of $A^*$ and eliminates forbidden sites using the basis.
The [second](even-phase59-check.cpp) solves the 59 binary coefficient
equations for $B+A^*$ and the even parity equation for $B$ directly.
For the former equations the primitive equality holds in the full
ring because the chosen lift of $\rho$ has odd weight. Both programs
enumerate the affine solutions and keep $|B|=20$.

| Quantity | First weight 19 | First weight 20 |
|---|---:|---:|
| First masks | 1,677,592 | 6,879,264 |
| Representatives | 57,848 | 237,216 |
| Inconsistent systems | 10 | 0 |
| Affine assignments | 59,231,232 | 242,909,184 |
| Balanced words | 14,844,758 | 60,971,388 |
| Peak at most 132 | 57 | 171 |
| Peak at most 120 | 2 | 1 |

## Three partner obstructions

The programs use the [transform and lag tests](even-phase59.md#two-power-calculations)
on the $2^{36}$ grid. In the transform test the vector error is
bounded by $2(|A|+20)$ grid units, at most 80. The lag test has
power error at most $1711/2^{36}$. The [checker](adjoint59.py)
recomputes the lag profiles and verifies the phase conditions on
all 228 retained words. The following intervals bound the peak
powers of the three words meeting the partner ceiling.

| First weight | Peak interval | Frequency | Coprime divisor |
|---:|---:|---:|---:|
| 19 | [118.2323522, 118.2323523] | 29 | 153281 |
| 19 | [118.3532285, 118.3532287] | 49 | 353 |
| 20 | [118.4200020, 118.4200022] | 1 | 233993 |

Each divisor $d$ of the required complementary norm $n$ satisfies
$\gcd(d,n/d)=1$ and $d=-1\bmod177$. This contradicts the
[partner norm condition](shift-ratio.md#excluding-the-rows-below-the-ceiling).
The [receipt](adjoint59.json) contains the counts, retained masks
and the three integer certificates.

## Repeated color norms

If two colors of $X$ have equal primitive overlap norms, **neither
factor admits a match of $X$ with $X^\dagger$ at any shift**.
By the [internal norm test](power-orders.md#reading-off-the-matches)
the ratio of the evaluations of $XX^*$, with ordinary reversal on
the word, is a cube root. That ratio is
$X_-X_+^*/(X_+X_-^*)=P_+/P_-$. One match would therefore force
two with a common shift. In this case each $P_\pm$ has order
3,033,169 modulo phases and shifts since the norm-one group
modulo these elements has that prime order.

## Replay

The first command checks the retained words. The remaining commands
repeat both enumerations and check the original binary phase case.

~~~sh
set -eu
python3 -IB adjoint59.py
D=$(mktemp -d)
c++ -std=c++17 -O3 -mpopcnt even-phase59.cpp -o "$D/scan"
c++ -std=c++17 -O3 -mpopcnt even-phase59-check.cpp -o "$D/direct"
python3 -IB adjoint59.py --scan "$D/scan" --direct "$D/direct"
python3 -IB even-phase59.py --scan "$D/scan" --direct "$D/direct" --compare even-phase59.json
~~~
