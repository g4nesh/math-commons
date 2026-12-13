# Five-vertex connectivity for the difference of a weighted gate

Local proof candidate for C37, 12 December 2026. No priority or
independent-review claim. The result gives necessary structure and
does not exclude every gate in this class.

**Theorem.** Suppose \(g(y,x)\) is Boolean of weighted degree at most
six on one bit of weight two and 16 ordinary bits, with \(g(0)=0\)
and all singleton values one. Write
\(d(x)=g(1,x)-g(0,x)\). Join two ordinary coordinates if some nonzero
monomial of this difference contains them both. The graph is
**5-vertex-connected**. In fact after fixing any four ordinary bits to
zero, the graph of the restricted difference on the remaining 12 bits
is connected. If removing at most four vertices disconnected the full
graph, we could retain 12 coordinates meeting two components. Fixing
omitted bits to zero cannot add crossing edges.

## 1. A split and its profiles

Suppose the claim fails for 12 retained coordinates, partitioned into
noninteracting parts of sizes \(m\le n\), so \(m+n=12\). Denote the
remaining four coordinates by \(R\). On the slice \(R=0\),
\[
 d(x,z,0)=1-p(x)-q(z).
\]
Indeed, define \(p(x)=1-d(x,0,0)\), and likewise for \(q\). Each is
nonnegative, integer-valued, zero at zero and at least one on every
singleton. Since \(p+q\le2\), both are Boolean, each fully sensitive
at zero, of real degree at most four. By Section 2 of
[the 14-coordinate argument](../separator/README.md), the block sizes
are at most nine. That section gives the integer profile enumeration
used here as well. For size three the coefficient sum at degree four
is required to be zero.

Denote their layer counts by \(P_i,Q_j\). The first checker generates
them from pair, triple and full-set counts, bounds all layer values
and applies the integer Parseval lower bound. To compute the level sum
of Walsh coefficients at degree \(j\) for \(8(1-2p)\) the checker uses
\[
 2^{-m}\sum_i (8\binom mi-16P_i) K(m,i,j),\qquad
 K(n,s,t)=[w^t](1-w)^s(1+w)^{n-s}.
\]
This follows by summing the Walsh transform over all supports of size
\(j\). For the two splits where an individual root is used later,
the profiles include every possible refinement described below.
No permutation symmetry is assumed.

## 2. A pair of disjoint signed polynomials

Work with two functions of the 16 ordinary inputs
\[
 H=32(1-g(0,\cdot)-g(1,\cdot)),\qquad D=16d.
\]
At every input \(HD=0\) and \(H^2+4D^2=1024\).
They have integral Walsh coefficients. Indeed the degree of \(d\)
is at most four, so substituting \(x_i=(1-\chi_i)/2\) in its integral
multilinear expansion proves integrality for \(D\). Also
\(H=32(1-2g(0,\cdot))-2D\), with degree at most six. Write \(h_S,d_S\)
for these two sets of coefficients. For any integer \(\lambda\), with
\(L=10^7\), we have
\[
 \sum_S [L(h_S^2+4d_S^2)+\lambda h_S d_S]=1024L
\]
by orthogonality. Here \(|d_S|\le16\), and \(d_S=0\) above degree four.

Group ordinary coordinates into classes of sizes \((m,n,4)\). At a cell
\(u=(i,j,k)\) let \(H_u,D_u\) be **sums** on that cell, and write
\(M=\binom mi\binom nj\binom4k\). At \(k=0\) we know
\[
 D_u=16(M-P_i\binom nj-Q_j\binom mi),\qquad
 |H_u|\le 32(P_i\binom nj+Q_j\binom mi-2P_iQ_j).
\]
The latter counts the inputs with \(p\ne q\). On a singleton, \(H_u\)
is the negative of this upper bound. Elsewhere, for \(k>0\), both
\(H_u+2D_u\) and \(H_u-2D_u\) lie between \(-32M\) and \(32M\).
The first sum equals \(-32M\) when the total input weight is one,
since it is the sum of \(32(1-2g(0,\cdot))\).

## 3. Integer energy cuts

List the four upper inequalities at each cell in the following order.

* At \(k=0\) the left sides are \(D_u,-D_u,H_u,-H_u\).
* At \(k>0\) they are \(H_u+2D_u,-H_u-2D_u,H_u-2D_u,-H_u+2D_u\).

Use the strongest indicated bound at the prescribed singleton cells.
Take a nonnegative integer combination of these inequalities. A character
with frequency counts \(a,b,c\) contributes
\(K(m,a,i)K(n,b,j)K(4,c,k)\) to its cell sum. Thus the combination
can be written \(\sum_S(A_S h_S+B_S d_S)\le C\), with \(A_S,B_S\)
depending only on those frequency counts. Necessarily
\[
 \sum_{|S|\le6}
 \min_{u,v}\{L(u^2+4v^2)+\lambda uv+A_Su+B_Sv\}
 \ \le\ 1024 L+C.
\]
The minimum uses integral \(u,v\), with \(-16\le v\le16\) and \(v=0\)
above degree four. For each \(v\) it suffices to try the two adjacent
integers bracketing \(-(A_S+\lambda v)/(2L)\). Multiply by the number
of supports of the given frequency type. Every profile ruled out by a
cut has a strict reverse inequality. Discovery used numerical linear
programming with a piecewise linear lower bound for integer squares.
Only exact integer inequalities are used here.

## 4. Two branches for the final cuts

Use the preceding cuts directly, mode 2. For \(m=3,6\) no profile
survives. For \(m=4,5\) split the remaining cases by the values of
\(g(0,\mathbf1-e_i)\) for the four coordinates of \(R\).

* If all four are zero (mode 1), replace the second upper bound at
  \(k=3,\ i+j+k=15\) by \(-32M\). This rules out every survivor
  in this branch.
* If at least one is one, choose such an \(i\). Replace the gate by
  its original value on \(x_i=0\) and by its value at the ordinary
  complement on \(x_i=1\), keeping the heavy input unchanged.
  This preserves the zero and singleton values, including \(e_i\).
  Each of \(H,D\) is changed to its even-frequency part plus
  \(\chi_i\) times its odd-frequency part. Thus their degree bounds
  are preserved and only even ordinary frequencies occur. The
  difference on \(R=0\) stays unchanged. This gives mode 0, where
  we need only the cells of total weight at most eight.

In mode 0 use an additional distinguished coordinate of the smaller
block. Choose one whose incident rejected-pair count for \(p\) is
at least average. If \(t_j\) counts the accepted \(j\)-sets containing
it, then
\[
 \max(0,P_j-\tbinom{m-1}j)\le t_j\le\min(P_j,\tbinom{m-1}{j-1}),
 \qquad m(m-1-t_2)\ge2(\tbinom m2-P_2).
\]
Use \(t_0=0\). Enumerate all these integer refinements.
The classes now have sizes \((1,m-1,n,4)\). In a cell \((b,i,j,k)\)
replace \(P_i\) by \(P_i-t_i\) if \(b=0\) and \(t_{i+1}\) if \(b=1\).
Replace \(\binom mi\) by \(\binom{m-1}i\). Use four factors for the
character sum and multiplicity. These cuts rule out all remaining
refinements.

## 5. Output and replay

Run `sh replay.sh` with assertions and standard-library Python 3.10+.
The first checker also replays a redundant 13-coordinate version, where
the final class has size three. The second checker handles the two hard
12-coordinate splits including the branch and root steps.

| Split | Profile pairs | After direct cuts | After mode 1 | Pairs sent to root in mode 0 | Rooted choices | Final |
|---|---:|---:|---:|---:|---:|---:|
| 3 + 9 | 80 | 0 | | | | 0 |
| 4 + 8 | 3010 | 30 | 0 | 30 | 47 | 0 |
| 5 + 7 | 7296 | 105 | 0 | 47 | 369 | 0 |
| 6 + 6 | 9025 | 0 | | | | 0 |

File names give the cut family, mode, retained dimension and smaller part.
The dual family uses \(\lambda=0\) and lists sparse nonnegative multipliers.
The joint and pivot families list pairs of \(\lambda\) and sparse
multipliers. Keys are four times the zero-based lexicographic cell index
plus the zero-based inequality index. In mode 0 first discard cells of
total weight above eight. A pivot file uses the additional root. The
receipt lists profile counts and the smallest positive scaled gap among
profiles removed at the corresponding stage.
