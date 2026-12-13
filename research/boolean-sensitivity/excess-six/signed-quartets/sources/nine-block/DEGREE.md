# Degree-six vertices force a nine-vertex clique

**Private computer-assisted proof candidate.** The result below uses the general six-unit inequality in private revision **f940621** and the profile bounds in its four-unit/pivot argument. Independent review is pending. We work with a normalized gate, without assuming that its excess equals six or restricting the signs of its quartets.

## Result

Let \(g(y,x)\) be Boolean on one bit of weight two and sixteen ordinary bits of weight one. Assume weighted real multilinear degree at most six, value zero at the origin, one at each singleton and invariance under complementing all ordinary bits. Put \(d=g(1,x)-g(0,x)\), \(D=16d\), \(H=32(1-g(0,x)-g(1,x))\). Use uniform Walsh coefficients. Let \(D_j\) denote the sum on frequencies of size \(j\), \(t=D_0\), \(k_i=-d(e_i)\), \(k=\sum k_i\). Join two ordinary inputs if a monomial of \(d\) contains both with nonzero coefficient. The quadratic coefficient at a pair is \(w_{ij}=1+k_i+k_j+d(e_i+e_j)\). Higher terms can create an interaction even at weight zero.

* The minimum degree is at least **six**. Every interaction at a degree-six vertex has positive quadratic weight.
* If **\(k=1\)** or **\(t\le0\)**, the minimum degree is at least **seven**.
* If a vertex has degree six, its nine nonneighbors induce a clique. All 36 internal weights are one, with at most one exception of weight two. The exception requires \(3\le t\le5\). In every case \(k=0\) and \(1\le t\le6\).
* Suppose deleting five labels leaves two groups of sizes two and nine with no interaction between them. All 36 weights inside the larger group are one. Both vertices of the smaller group have degree six, and \(k=0,\ 3\le t\le5\). The [exact remaining list](check.log) has 15 parameter combinations for this split.

Minimum degree does not imply the corresponding vertex-connectivity. Five-connectivity from the previous argument remains the general connectivity bound. The remaining lists do not certify existence.

## The elementary part

For disjoint nonempty blocks \(A,B\) with no interactions between them and remaining labels \(C\), write a subset as input by its support. At \(C=0\),
\[
 d(X\cup Y)=1-p(X)-q(Y),\quad p(X)=1-d(X),\quad q(Y)=1-d(Y)
\]
for \(X\subseteq A,Y\subseteq B\). Indeed there is no mixed monomial. Each function is integer, nonnegative, zero at the origin and at least one at every singleton. As \(p+q\le2\), both are Boolean and accept all singletons. All flags lie in \(C\).

For a normalized Boolean quartic on \(n\) variables let \(Q_s\) count accepted \(s\)-sets. The totals \(v_j\) of its multilinear coefficients satisfy
\[
 Q_s=\sum_{j\le\min(s,4)}v_j\binom{n-j}{s-j}.
\]
Enumerate \(Q_2,Q_3,Q_n\), using \(Q_0=0,Q_1=n\) to recover \(v_0,\ldots,v_4\). Test every layer. For the sign \(8(1-2q)\), all Walsh coefficients are integers by multilinear inversion. The sum on level \(j\) is
\[
 2^{-n}\sum_s(8\binom ns-16Q_s)\,[u^j](1-u)^s(1+u)^{n-s}.
\]
Balancing a fixed integer sum among \(\binom nj\) entries minimizes the sum of squares when the entries differ by at most one. The total cost is at most 64. This is the original separator test, reimplemented here. At size ten no profile passes. At size nine exactly ten pass, all with \(Q_9=0\), and the pair \((Q_2,Q_3)\) identifies each one. A larger fully sensitive block would restrict to ten. Thus a vertex cannot have ten nonneighbors.

Here is a further restriction when \(|B|=9\). For any \(T\subseteq C\), the difference \(d(T\cup X\cup Y)-d(T\cup Y)\) is independent of \(Y\). If \(d(T)=0\) and some \(X\) makes the difference negative, then \(d(T\cup Y)\ge0\) for every \(Y\). On the nine variables of \(B\) and one new bit \(z\), the function \(1-d(Y\cup zT)\) would be a Boolean quartic accepting all singletons and vanishing at zero. Here \(zT\) selects all of \(T\) or none. Identifying variables and multilinearizing cannot increase degree. This contradicts the size-ten test. If \(d(T)=-1\) and some \(X\) increases it, then \(d(T\cup Y)\le0\). Now use \(1-d(Y\cup zT)-z\) for the same contradiction.

In particular, take \(T\) to be a single cut label and \(X\) one label of \(A\). A nonflagged cut label has positive weight into \(A\). A flagged one has weight exactly one into \(A\). A degree-six vertex has nine nonneighbors, so all its incident interactions have positive weight. In the two-plus-nine split, the two outside vertices each have at most six neighbors, and the minimum-degree bound forces equality. Pairs within \(B\) have weight one when accepted by \(q\), and two when rejected.

## The signed energy calculation

Use the previous profile results \(k\le1\), \(-2+2k\le t\le6-k\), \(D_2=-32-4k-2t<0,\ D_4=48+4k+t>0\). Write \(h_S,d_S\) for the Walsh coefficients of \(H,D\). Both are integral, have only even frequencies and have degrees at most six and four. In \(D\) omit frequencies meeting both \(A\) and \(B\), since the interaction vanishes. Pointwise \(H^2+4D^2=1024\). The earlier bound gives
\[
 \sum_{S\ne\emptyset}d_S^2-(D_4-D_2)=\mathcal E\ge6.
\]
Use \(L=1{,}280{,}000{,}000,\ R=L/128,\ J=4L-R\). Subtracting \(J(\mathcal E-6)\) from the scaled energy gives
\[
 L\sum_S h_S^2+4Lt^2+R\sum_{S\ne\emptyset}d_S^2+J(D_4-D_2)
 \ \le\ 1024L-6J.
\]
This direction is essential. The bound applies even if the actual excess is larger.

### Cells and rows

Take dimensions \((m,9,7-m)\) with \(m=1,2\), in order \(A,B,C\). Use cells of input weights \((i,j,s)\) with total at most eight in lexicographic order. For a frequency of block sizes \(f\), its sum over a cell is the product of three character layer sums. Thus the sums \(H_c,D_c\) over the cell are linear in the grouped Walsh sums, without any symmetry assumption within blocks. Let \(M\) be the cell size, \(P_i,Q_j\) the accepted counts for \(p,q\).

* At \(s=0\), put \(U=P_i\binom9j+Q_j\binom mi\). Require \(D_c=16(M-U)\) and \(|H_c|\le32(U-2P_iQ_j)\). The latter counts the disagreement inputs. At a singleton \(H_c\) equals the negative endpoint.
* Otherwise both \(H_c+2D_c\) and \(H_c-2D_c\) are between \(-32M\) and \(32M\). At the cut singleton cell \(H_c+2D_c=-32M\) and \(D_c=-16k\).
* Require the constant coefficient of \(D\) to equal \(t\). For \(m=1,(Q_2,Q_3)=(34,44), k=0,t=5\) split on the integer sum of \(H\) coefficients with block sizes \((1,0,5)\). It is at most \(-4\) or at least \(-3\). Both branches have certificates.

The row generator **constraints** in [check.py](check.py) fixes the indexing. Each equality is two inequalities. A certificate lists a branch key \((m,P_m,Q_2,Q_3,k,t,\text{split})\) and sparse pairs of zero-based row indices with nonnegative integer multipliers. The split flag is 0 for no split, 1 for the upper branch and −1 for the lower branch.

### Exact contradiction

Add the weighted inequalities to the energy bound. Every single coefficient now contributes \(a u^2+b u\) with positive integer \(a\). Its exact minimum over integral \(u\) occurs at one of the integers bracketing \(-b/(2a)\). Sum this lower bound over all coefficients, multiplying each group by its exact number of supports. A positive excess over the combined right-hand side contradicts the assumed branch. Relaxing the coefficients to independent integers here can only decrease the lower bound.

| Smaller block | Original parameter combinations | Certificates | Unexcluded combinations | Smallest positive gap in scaled units |
|---|---:|---:|---:|---:|
| 1 | 150 | 118 | 33 | 232,259,809 |
| 2 | 300 | 285 | 15 | 7,045,163 |

The extra certificate in the first row handles the two-way integer split. For the first row \(Q_2\) is 35 or 36 among all survivors. For the second it is always 36. Every survivor has \(k=0\). These facts give the claimed graph bounds.

## Verification

Run **bash replay.sh** with Python 3.11 or later, assertions enabled and GNU coreutils. [The second checker](direct.py) enumerates block characters directly using bit masks, computes each right-hand side by a separate cell decomposition, minimizes by nearest distance and checks the summary against the complete key set. It uses the earlier profile routine in **extension-profiles.py**. Both versions agree and reject damaged controls. This is internal replication.

The optional **find-cuts.py** used linear programming to suggest multipliers and requires NumPy and SciPy. Solver status and floating-point values have no role in either proof check. The supplied integer tables are the evidence. The earlier six-unit proof and scalar bounds must be reviewed separately.
