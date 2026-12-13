# A weight-two input has at most one rejected neighbor

Computer-assisted local proof candidate, 12 December 2026. No priority or
independent-review claim.

**Statement.** Let \(g(y,x)\) be Boolean of weighted real multilinear
degree at most six, with \(y\) of weight two and 16 ordinary bits \(x\).
Assume \(g\) vanishes at zero and takes value one on every singleton.
Then at most one \(i\) has \(g(1,e_i)=0\). This leaves both the general
existence question for such gates and unrestricted C37 open.

## 1. Complement reduction

Call these \(k\) coordinates exceptional, and write \(z\) for the number
of ordinary pairs with \(g(0,e_i+e_j)=0\). Substitute the three-bit
not-all-equal function for \(y\). It has real degree two, accepts all
singletons and all pairs, and vanishes at both ends. The resulting
normalized 19-bit degree-six function \(f\) has \(3k+z\) rejected pairs.
The signed Parseval bound in the first three displays of
[the 11-cycle note](../../prime11/README.md) applies without symmetry.
For completeness, let \(c_S\) be the integral Walsh coefficients of
\(32(1-2f)\), with character \(\chi_S=(-1)^{\sum_{i\in S}x_i}\). Give
levels zero through six weights \((7,1,1,-1,-1,1,1)\), denoted by
\(\epsilon_j\). Four times the weighted coefficient sum is the linear
combination of the input layer sums at \(0,1,2,18,19\) with coefficients
\((78,-12,1,1,-12)\), checked on each character size zero through six.
Thus if \(r\) complementary singletons are rejected,
\[
 -12\le\sum_S c_S(c_S-\epsilon_{|S|})
 =192-16(3k+z+r)-192 f(\mathbf1).
\]
Only the constant can cost less than zero. Consequently \(3k+z+r\le12\).
There are at least \(16-r>k\) ordinary coordinates with
\(g(0,\mathbf1-e_i)=1\). Choose one outside the exceptional set.
Replace \(g(y,x)\) by its original value for \(x_i=0\) and by
\(g(y,\mathbf1-x)\) for \(x_i=1\). This is normalized and preserves all
the original exceptional coordinates. Each odd ordinary Walsh character
picks up a factor \(\chi_i\) and every even one stays the same.
The ordinary degree limits six and four on the two coefficients of
\(1,y\) are even, so the replacement respects them. It suffices to prove
the statement with only even ordinary frequencies. Below \(k,z\)
refer to this last gate.

## 2. Scalar profiles

Use the functions
\[
 D=16d=16(g(1,x)-g(0,x)),\qquad
 G=32(1-2g(0,x)),\qquad H=G-2D.
\]
They have integral Walsh coefficients by integer multilinear inversion
followed by substitution \(x_i=(1-\chi_i)/2\), with degrees at most four,
six and six respectively. Pointwise \(HD=0\) and \(H^2+4D^2=1024\).
Write \(A_j\) for the sum of level \(j\) Walsh coefficients of \(A\)
and \(r_I(A)\) for the sum over all supports containing \(I\).
The latter is \((-2)^{-|I|}\) times the multilinear coefficient of
\(x_I\). Denote exceptional indicators by \(k_i\), ordinary rejected-pair
indicators by \(z_{ij}\) and their degrees by \(z_i\). Then
\[
 r_i(D)=8(1+k_i),\quad r_i(G)=32,\quad
 r_{ij}(G)=16(1+z_{ij}),\quad r_{ij}(D)=4w_{ij},
 \qquad w_{ij}=1+k_i+k_j+d(e_i+e_j).
\]
Put \(t=D_0,a=H_0\). Sum these incidence identities, using
\(G(0)=32,D(0)=16\), to get
\[
 \begin{aligned}
 D_2&=-32-4k-2t,&D_4&=48+4k+t,\\
 H_2&=64-3a+4z+8k-2t,&H_4&=-256+3a-8z-8k+4t,\\
 H_6&=192-a+4z-2t.
 \end{aligned}
\]

Parseval and integrality give
\[
 a^2+\sum_{j>0}|H_j|+4(t^2+\sum_{j>0}|D_j|)\le1024.
\]
For every input layer of size \(s\le8\), its sums \(h,d'\) of \(H,D\)
must satisfy \(|h|+2|d'|\le32\binom{16}s\). Compute these sums by
multiplying each level sum at level \(j\) by
\(K(16,j,s)=[w^s](1-w)^j(1+w)^{16-j}\), then adding.
The checker profiles.py uses \(0\le k\le16,\ 0\le z\le120,\ |t|\le16,\
|a|\le32\). It leaves 589, 167, 8 candidates at \(k=0,1,2\)
respectively and none above. In the eight candidates with \(k=2\),
\[
 0\le S=1024-a^2-4t^2-(H_2-H_4+H_6)-4(D_4-D_2)\le30.
\]

## 3. Incidence refinements at the two exceptional coordinates

Write \(u,v\) for the two exceptional coordinates. Let \(x_i,y_i\)
be the level-two incident sums of \(H,D\) respectively, and let a
subscript \(j,i\) denote an incident sum on level \(j\). The formulas
\[
 y_i=12(1+k_i)-2\sum_{j\ne i}w_{ij},\quad
 D_{4,i}=8(1+k_i)-y_i,\quad H_{6,i}=72+8z_i+x_i+2y_i,\quad
 H_{4,i}=16(1-k_i)-x_i-H_{6,i}
\]
follow by summing the pair incidences around \(i\) and using the first
incidence identities. Both \(x_i,y_i\) are even. Indeed summing
\(r_T(G)\) over triples through \(i\) gives
\(3G_{4,i}+10G_{6,i}=600+56z_i+4(x_i+2y_i)\), divisible by eight.

Let \(b,c\) be the individual \(D,H\) coefficients at \(uv\), let
\(w=w_{uv}\), \(q=z_{uv}\), \(Z=z_u+z_v\), \(X=x_u+x_v\),
\(Y=y_u+y_v\), and let \(R\) be the level-four \(H\) incidence at \(uv\).
Level-four and six incidences at \(uv\) are
\[
 D_{4,uv}=4w-b,\qquad
 H_{6,uv}=8(2-w+2q)-c-R,\qquad R\equiv-2c+2b\pmod4 .
\]
The congruence follows by summing \(r_T(G)\) over triples through \(uv\),
since \(2G_{4,uv}+4G_{6,uv}\) is divisible by eight.

These data split every positive level into three classes indexed by
the number \(p=0,1,2\) of exceptional coordinates in the frequency.
For level sum \(A\), summed incidence \(B\) through \(u,v\), and
joint incidence \(C\), the three sums are \(A-B+C,B-2C,C\).

The loop bounds of pairs.cpp include every possibility.
We have \(2\le w\le4,\ [w=4]\le q\le z,\ 2q\le Z\le z+q\).
Here \(z\le1\) in the eight profiles. For a coefficient \(s\) on a
level signed \(\sigma=\pm1\) in the expression defining \(S\), its
contribution to \(S\) is \(s(s-\sigma)\), multiplied by four on a
\(D\) level. Thus the total distance of all nonconstant \(H\)
coefficients from their respective intervals with endpoints
\(0,\sigma\) is at most 15. For \(D\) the total distance is at most
three. Consequently \(-4\le b\le3,\ -5\le c\le6,\ -30\le X\le60\)
and \(-36\le Y\). Each exceptional \(i\) satisfies
\(\sum w_{ij}\ge14+2\), so \(Y\le-16\). The level-four joint class
has size 91, giving \(-106\le R\le15\). The checker takes
\(R=-2c+2b+4j\) with \(-40\le j\le15\), which covers this range.

For \(\ell=0,\pm1,\pm2\) test the Parseval identities
\[
 \sum_S\big((\widehat H_S+\ell\widehat D_S)^2
                   +(4-\ell^2)\widehat D_S^2\big)=1024 .
\]
Lower bound each of these square sums separately in each class by
balancing its integer entries. A class of size \(m\) and absolute sum
\(jm+r\) with \(0\le r<m\) costs at least \(mj^2+(2j+1)r\).
At level \(j\) and index \(p\), class size is
\(\binom2p\binom{14}{j-p}\). A frequency in this class contributes
\(K(2,p,s)K(14,j-p,t')\) on the input cell with \(s\) exceptional and
\(t'\) other bits set. For \(s=0,1,2\) and \(0\le t'\le7\) require
\[
 h\equiv0\bmod32,\quad d'\equiv0\bmod16,\qquad
 |h|+2|d'|\le32M,\qquad M+h/32+d'/16\equiv0\bmod2
\]
for the sums of \(H,D\) in the cell of size \(M\). These conditions
are necessary because each input contributes one sign after the two
functions are divided by 32 and 16 respectively.

## 4. One survivor and a parity contradiction

The only survivor has \((t,a,z)=(4,0,0)\) and
\((b,w,Y,q,Z,X,c,R)=(-1,2,-22,0,0,4,-3,-4)\). The class sums are

| Level | \(H\) | \(D\) |
|---|---|---|
| 2 | 65, 10, −3 | −27, −20, −1 |
| 4 | −152, −100, −4 | 15, 36, 9 |
| 6 | 87, 90, 7 | 0, 0, 0 |

Distinguish \(i=u\) or \(v\). Write \(x=x_i,\ y=y_i,\ E=72+x+2y\).
The triples of class sums for frequencies containing \(i\) and omitting
the other exceptional coordinate, ordered by level, are
\[
 (x+3,-x-E+4,E-7),\qquad (y+1,7-y,0)
\]
for \(H,D\). To compute cell sums with the exceptional input exactly
\(\{i\}\) and \(t'\) others, retain the \(p=0\) class, negate the
\(p=2\) class, and subtract twice each of these displayed entries
from its \(p=1\) class sum, before multiplying by the corresponding
\(K(14,j-p,t')\). The count of inputs with \(g(1,\cdot)=1\)
is \((32M-h+2d')/64\). At \(t'=2,3\) respectively this gives
\[
 x/2-4y-45,\qquad 4x-14y-156.
\]
The first expression sums to zero for the two choices of \(i\) since
\(X=4,\ Y=-22\). Thus both counts at \(t'=2\) vanish, giving
\(x=8y+90\). The second count becomes \(18y+204\ge0\), whence
the even integer \(y\) is at least \(-10\). Their sum cannot be \(-22\).

## Replay

Run sh replay.sh with standard Python 3.10+ and g++ supporting C++17.
The replay compares the 8 coarse and 1 split candidates with coarse.txt
and split.txt. The alternative recurrence in verify.py checks the last
candidate, the two affine count formulas, and a degree-six control gate
on four active ordinary bits with twelve dummies. The control tests cell
sums only. It has no sensitivity assumption on the dummies. Unit errors
must be detected, and dropping parity permits the final two count tests
at \(x=2,y=-11\). Only profiles.py, pairs.cpp, verify.py, replay.sh,
coarse.txt and split.txt are used by the replay. Other local explorations
are superseded and have no evidentiary role.
