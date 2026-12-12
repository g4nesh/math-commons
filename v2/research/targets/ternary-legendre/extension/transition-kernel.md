# A bound on directed transitions for every odd period

Let $n=3h-1$ be odd. In one row of a ternary Legendre pair, choose
any ordered letters and a nonzero shift $t$. Then the number of sites
carrying the first letter with the second letter at distance $t$ ahead
is **strictly less than $61h/62$**. Consequently it is at most $h-2$
for $h\ge62$. Also, for $h\ge38$ the deficient mask cannot be translated
into a majority mask, even allowing containment.

No quotient condition is required. The [elementary estimates](majority-translation.md)
give weaker constants without the polynomial certificate. The
[separate enumeration](transition.md) gives the bound $h-2$ at
$h=18,20$, below the range of the general argument.

## Indicators and a weighted power estimate

For equal letters the [single-color argument](majority-translation.md#all-transitions-in-one-row)
already gives fewer than $11h/12$ transitions. Take different colors
with indicator vectors $E,F$. Write $Z$ for translation by $t$, so
$(ZH)_i=H_{i-t}$, and define
\[
 G=Z^{-1}F,\quad M=(E+G)/2,\quad R=(E-G)/2,\quad T=|R|.
\]
Let $e$ be 1 if one of the two colors is deficient, and 0 otherwise.
Write $h-r$ for the transition count $|E\cap G|$. Then
\[
 s=|E\mathbin{\triangle}G|=2r-e,\qquad
 m=\sum_i M_i=h-e/2,\qquad
 \|M\|^2=m-s/4,\quad \|R\|^2=s/4,\quad \sum_i T_i=s/2.
\]

At frequency $k$ use $\theta=2\pi kt/n$, $u=\cos\theta$ and
$c=\exp(i\pi/3)$. Take positive exponentials in the unnormalized
Fourier transform. By the [one-row power ceiling](majority-translation.md),
after naming the colors $\omega,\omega^2$ and giving the rest value 1,
\[
 |\widehat E+c\widehat F|^2\le 2h \qquad(k\ne0).
\]
The [certificate](transition-kernel.py) gives an even cosine polynomial
$q$ and odd sine polynomial $v$ of degree 20. It checks
\[
 w=q-v/\sqrt3\ge0,\qquad
 B=(2+u)q+\sin(\theta)v\ \ge\ 4/5-u,\qquad
 \langle w\rangle\le99/250 .
\]
Here $\langle\cdot\rangle$ denotes the sum over all $n$ frequencies
divided by $n$. A prime on the brackets omits $k=0$ with the same
denominator.

Put $D=4q-B$, $b=q\sin(\theta)-uv$. The term
$\widehat E+c\widehat F$ equals
$(1+ce^{i\theta})\widehat M+(1-ce^{i\theta})\widehat R$. Expand
its squared modulus with weight $w$ and average at $k,-k$. Since the
masks are real, only even coefficients on the two squares and an odd
coefficient on the imaginary product remain. Thus
\[
 \frac{99}{125}h \ \ge\
 \langle w|\widehat E+c\widehat F|^2\rangle'
 =\left\langle B|\widehat M|^2+D|\widehat R|^2
     -2b\,\Im(\widehat M\overline{\widehat R})\right\rangle'.
\]

## Accounting for the changed sites

For a real vector $H$ put $C_H(j)=\sum_i H_iH_{i+jt}$.
Disjointness of $E,F$ gives $G_i E_{i+t}=0$. Write $A=E\setminus G$
and $L=G\setminus E$, using the same letters for sets and indicators.
On an edge $i\to l=i+t$,
\[
 M_iM_l+T_iT_l\le(A_i+L_l)/2.
\]
Indeed, a positive product needs either $i\in A$ or $l\in L$.
If both endpoints are changed then the left side is $1/2$, and with
one changed endpoint it is at most $1/2$. Summing gives
$C_M(1)\le s/2-C_T(1)$. The $B$ term therefore satisfies
\[
 \langle B|\widehat M|^2\rangle'
 \ge \tfrac45(m-s/4)+\frac{m^2}{5n}-\frac{s}{2}+C_T(1).
\]
The positive principal correction comes from omitting $k=0$ in
$4/5-u$.

Write $D=d_0+\sum_{j=1}^{21}d_j\cos(j\theta)$ and
$b=\sum_{j=1}^{21}b_j\sin(j\theta)$. Parseval and
$|C_R(j)|\le C_T(j)$ give
\[
 \langle D|\widehat R|^2\rangle'
 \ge (d_0-D(0))s/4-\sum_{j=1}^{21}|d_j|C_T(j),
\]
since $D(0)=q(0)\ge0$ and $|\widehat R(0)|^2/n\le s/4$.
For the mixed term use $T_i\le M_i\le1-T_i$. Orthogonality gives
\[
 \begin{aligned}
 2\left|\left\langle\sin(j\theta)
       \Im(\widehat M\overline{\widehat R})\right\rangle'\right|
 &\le\sum_i T_i|M_{i+jt}-M_{i-jt}|\\
 &\le \sum_i T_i(1-T_{i+jt}-T_{i-jt})
 =s/2-2C_T(j).
 \end{aligned}
\]
This saving at two changed endpoints pays for the off-diagonal
terms in the estimate for $D$. In detail, let
\[
 \lambda_j=\max\left(|b_j|,\frac{|d_j|-[j=1]}2\right).
\]
Increase $|b_j|$ to $\lambda_j$ in the last cost. The coefficient of
$C_T(j)$ in the combined lower bound is now
$2\lambda_j-|d_j|+[j=1]\ge0$. Discarding these nonnegative terms gives
\[
 \frac{99}{125}h\ge\frac45m+\frac{m^2}{5n}-\frac{s}{2}K,
 \quad
 K=\frac75+\sum_j\lambda_j-\frac{d_0-D(0)}2
   =\frac{18371653}{4000000}<\frac{23}{5}.
\]

## Consequences

For $e=0,1$ direct expansion gives $m^2/n\ge h/3-2e/9$.
Consequently
\[
 \frac{28}{375}h
 \le \frac{K}{2}s+\frac49 e
 \le \frac{23}{5}r .
\]
In particular $r>h/62$. Two majority masks differ in more than $h/31$
positions after any translation. For containment of a deficient mask
in a majority mask we would have $s=e=1$, impossible for $h\ge38$
since $38\cdot28/375>23/10+4/9$.

## Verifying the coefficients

Run the following from this directory using standard Python.

~~~sh
python3 -IB transition-kernel.py
~~~

The tuples `Q` and `V` give the cosine and sine coefficients in
ascending order, scaled by $10^6$. A numerical linear program suggested
the coefficients. Every check uses integers or rational numbers.
For positivity, convert $q$ and $v/\sin\theta$ into polynomials in
$u$ by the three-term Chebyshev recurrence. Check $q>0$,
$3q^2-v^2>0$ and $B-4/5+u>0$ on $[-1,1]$. A positive constant term
exceeding the sum of the other absolute coefficients certifies an
interval. Otherwise substitute $(u-1)/2$ and $(u+1)/2$ and clear
denominators. The checks use 17, 81 and 61 final intervals respectively.

The order of $t$ is odd, at least five and prime to three. Only cosine
terms with index divisible by this order contribute to the average.
It suffices to check the possible orders through 20 and one larger
order, since all larger ones give the constant term. Finally the
checker expands the two products for $D,b$ by angle addition and
verifies both identities again as polynomials in $u$. The resulting
values are $\sum_j\lambda_j=1785451/500000$,
$d_0=1511991/2000000$ and $D(0)=9/500000$.
