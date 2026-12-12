# Winding bounds from signed overlaps

If a period-53 or period-59 pair shares one color after translation
or reflection, let $D_j$ be the first row's winding at lag $j$.
Then
\[
 \boxed{\sum_{j=1}^{(p-1)/2}D_j^2\le
 \begin{cases}166 & p=53,\\196 & p=59.\end{cases}}
\]
The second row has opposite windings. A shared deficient color also
forces the agreement counts of each row to differ from their mean
on **at least three** lags up to sign. This argument imposes no
quotient weight restriction.

The [refinement by consecutive runs](shared-winding-runs.md) lowers
the bounds to 156 and 194 by revisiting six combinations of sizes.

## Three overlaps

Use the [shared-color energy notation](shared-color-energy.md#an-exact-identity).
Put $p=3h-1$, $n=(p-1)/2$. Align the common color $E$, of size $e$,
using conjugate reversal first in the reflected case. Off $E$ let $W$
be signed on the extra agreements $C$ and $\delta$ on the switches
$S$, of sizes $c,s$. Sums without limits below are over $1\le j\le n$.
Write
\[
 m=EE^*,\quad a=WW^*,\quad b=\delta\delta^*,\quad H=E^*W,
 \qquad E^*\delta=T+D,\quad W^*\delta=U+V ,
\]
where $H,T,U$ are symmetric and $D,V$ are skew. All five cross terms
vanish at zero lag. In particular $U_j$ is the first row's number
of unchanged letters at lag $j$ minus $h-1$. At each nonzero lag
the real equation and the two total sign counts give
\[
 3m_j+a_j+b_j=2e-h-1,\qquad
 \sum a_j=-\lfloor c/2\rfloor,\qquad
 \sum b_j=-\lfloor s/2\rfloor.
\]
Indeed the squared sign sums are $c\bmod2$ and $s\bmod2$.
Taking the squared norms of $H$ and $W^*\delta$ gives
\[
 \sum H_j^2=ec/2+\sum m_j a_j,\qquad
 \sum(U_j^2+V_j^2)=cs/2+\sum a_j b_j .                    \tag{1}
\]
Thus with $N=(4hs-s^2+(2e-h-1)(s\bmod2))/2$, the energy identity
reduces to
\[
 N-3\sum D_j^2=3\sum T_j^2+cs/2+\sum(b_j^2+a_j b_j).      \tag{2}
\]

## Lower bounds and a moment condition

By [winding parity](common-color-parity.md) and the [other parity
identities](shared-color-energy.md#lower-bounds-for-the-remaining-squares),
\[
 H_j\equiv U_j\equiv D_j,\quad
 T_j\equiv m_j+e,\quad V_j\equiv a_j+c\pmod 2.
\]
The number of odd $D_j$ is positive and even. Thus $\sum H_j^2$
and $\sum U_j^2$ are at least two, and $\sum D_j^2$ is even.
Also $\sum T_j^2\ge t$, where $t=2$ for even $s$ and $t=e/2$
for odd $s$. For even $s$ the list is nonzero with sum zero, and
for odd $s$ the absolute value of its sum is $e/2$.

For $e=h-1$ we can strengthen the lower bound on $\sum U_j^2$ to
four. Indeed $W(1)=\delta(1)=T(1)=0$, and $EU=WT$ by symmetry
of $E^*W$. Substitute $Z=1+x$ modulo $(p,x^3)$, a valid cyclic
substitution since $(1+x)^p=1+x^p$ in characteristic $p$. Symmetry
gives zero linear coefficient for $T$, so $WT=0$ in this truncation.
As $E(1)=e$ is invertible, $U=0$ there. Hence
\[
                 \sum U_j=0,\qquad \sum j^2 U_j=0\bmod p .
\]
The first equality holds over the integers since $U(1)=0$. If the
list were supported at only two representative lags, the entries
would be opposites and their indices have different squares modulo
$p$. The entries have magnitude at most $c<p$, so both would vanish.
This proves the three-lag assertion. The sum of squares is even and
therefore at least four. Below use $u=4$ in this case and $u=2$
otherwise.

## Bounding the large signed overlaps

For $c\le n$ and $k\ge0$ an integer, put
$P_k=\binom{\max(0,c-k)}2$. We use
\[
                     \sum (|a_j|-k)_+\le P_k .              \tag{3}
\]
Indeed $|a_j|$ is bounded by the unsigned difference count of $C$.
Here is the needed case of Pollard's inequality. For nonempty
$A,B\subset\mathbb F_p$ with $|A|+|B|\le p$ and
$1\le k\le\min(|A|,|B|)$, the counts $r$ of sums from $A+B$
satisfy $\sum_x\min(r(x),k)\ge k(|A|+|B|-k)$.

To prove it assume $|A|\ge|B|$ and induct on $|B|$. A singleton is
immediate. Translate $B$ to make its intersection $I$ with $A$ of
size $0<i<|B|$. Otherwise all translates meeting $A$ are contained
in $A$, so a nonzero difference of elements of $B$ preserves $A$,
impossible at prime order. Translation only permutes the counts.
The sum counts decompose as the counts for $I,A\cup B$ plus those
for $A\setminus I,B\setminus I$. If $i\ge k$, apply induction to
the first term. Otherwise count it in full since each entry is at
most $i$, and use induction at $k-i$ on the second. Writing
$L=|A|+|B|$, this yields
$i(L-i)+(k-i)(L-i-k)=k(L-k)$ as required.

Apply the inequality to $C,-C$ and subtract from $c^2$. The sum
of the excesses above $k$ is at most $(c-k)^2$ for $0\le k\le c$.
Remove the zero lag contribution $c-k$ and divide by two to get
(3). For $k>c$ the left side vanishes.

## Integer certificate

The [checker](shared-winding-bound.py) uses twelve tuples
$(q,\alpha,\beta,r,f,g,x,k,z)$ with $q>0$, $0\le r\le3q$ and
$f,g,x,k,z\ge0$. For each, take the minimum $l$ of
\[
 q(b^2+ab)-\alpha a-\beta b+r i+f(v-ab)-gma+x|a|+z(|a|-k)_+
\]
over single-lag triples $0\le m<e$, $|a|<c$, $|b|<s$ satisfying
$3m+a+b=2e-h-1$, with $i=(m+e)\bmod2$ and $v=(a+c)\bmod2$.
The strict overlap bounds follow because no nonempty proper
support is invariant under a nonzero shift.

Sum the inequality over lags. Use $\sum i\le\sum T_j^2$,
$\sum(v-ab)\le cs/2-u$ and $\sum ma\ge2-ec/2$ from (1).
Equations (2) and (3) give
\[
\begin{split}
 q(N-3\sum D_j^2)\ \ge\ &
 nl-\alpha\lfloor c/2\rfloor-\beta\lfloor s/2\rfloor
 +(3q-r)t+qcs/2\\
 &-f(cs/2-u)-g(ec/2-2)-xP_0-zP_k .
\end{split}
\]
Round the resulting upper bound on $\sum D_j^2$ down to an even
integer. The multipliers were found by linear programming. Their
verification needs only integer arithmetic. For $c>n$ it suffices
to use $3\sum D_j^2\le N$ directly from the original energy identity.

Allow all $c,s\ge7$ by the [six-site exclusions](common-color-six.md).
A deficient shared color forces both even, and at 53 the
[agreement congruence](shared-color-sum.md) always forces $c$ even.
The table lists the largest bound over each group, and all sizes
giving that bound under these tests.

| Period | $e$ | Switch parity | Upper bound | Switch counts at the bound |
|---:|---:|:---|---:|:---|
| 53 | 17 | Even | 166 | 26 |
| 53 | 18 | Odd | 164 | 25 |
| 59 | 19 | Even | 194 | 26, 28, 30, 32 |
| 59 | 20 | Even | 196 | 26 |
| 59 | 20 | Odd | 196 | 27 |

These are necessary bounds. Attainability is open.
Run `python3 -IB shared-winding-bound.py` for all size cases,
the norm and parity checks on [four relaxed examples](shared-color-sum.md#checking-the-hypotheses-separately)
and a direct test of (3) on all 5,196 nonempty masks of size at most
half at primes 5, 7, 11 and 13.
