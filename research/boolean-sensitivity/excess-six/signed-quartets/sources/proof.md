# A doubled quartet and two exceptional pairs at excess six

**Conditional exclusion.** Assume a normalized Boolean gate \(g(y,x)\) of weighted multilinear degree at most six, with weight two on \(y\), unit weights on sixteen ordinary bits, value zero at the origin, value one on all singletons and invariance under simultaneous complementation of the ordinary bits. Write \(d(x)=g(1,x)-g(0,x)\) and use uniform Walsh coefficients of \(D=16d\). The following pattern is impossible.

* There is one quartet \(Q\) of coefficient 2 and the other quartets have coefficients 0 or 1.
* Two distinct pairs each have coefficient \(+1\) or \(-2\), in any combination. Every other pair has coefficient 0 or \(-1\).

All intersections between the exceptional pairs, \(Q\) and the possible flag are allowed. The proof uses no previous exclusion at excess six.

## Input facts and graph reduction

[SOURCE](SOURCE) identifies the private revision and input hashes. Use the **pivot** profile bounds and the **extension** five-connectivity result. The **clean** note gives background on links and complexes. Put \(k_i=-d(\{i\})\in\{0,1\}\), \(k=\sum k_i\le1\), and call the flag, if present, \(u\). Put \(t=D_0\), with \(-2\le t\le6\) for \(k=0\), \(0\le t\le5\) for \(k=1\). These upper bounds still cover the 426 and 92 rows of the pinned 518-profile table. We use the full bounds so that the finer scalar screening is unnecessary here.

Write \(b_e,a_X\) for pair and quartet coefficients and \(D_j\) for the sum at level \(j\). Only levels zero, two and four occur. Walsh inversion, or evaluating the multilinear coefficients, gives
\[
\begin{aligned}
D_2&=-32-4k-2t,\qquad D_4=48+4k+t,\\
d(S)&=1-\sum_{i\in S}(1+k_i)+\sum_{e\subseteq S}w_e
       -\sum_{T\subseteq S}l_T+\sum_{X\subseteq S}a_X\ \in\{-1,0,1\},\\
w_{ij}&=1+k_i+k_j+d(\{i,j\}),\qquad
l_T=\tfrac12\sum_{X\supset T}a_X\in\mathbb Z_{\ge0},\\
\sum_e w_e&=(D_2+6D_4)/4=64+5k+t\le70+4k,\\
\sum_{T\supset e} l_T&=\sum_{X\supset e} a_X=4w_e-b_e,\\
\sum_{e\ni i}(2w_e+b_e)&=12(1+k_i),\qquad
\sum_{X\ni i}a_X=2\sum_{e\ni i}w_e-4(1+k_i).
\end{aligned}
\]
Here \(e,T,X\) denote pairs, triples and quartets. For example the total incidence through \(i\) in \(D\) is \(8(1+k_i)\), and the pair incidence is \(4w_e\). Integrality of \(l_T\) follows from integer multilinear coefficients. The excess \(\mathbb E D^2-t^2-|D_2|-|D_4|\) is \(\sum_e b_e(b_e+1)+\sum_X a_X(a_X-1)\), which is six in these cases.

The link at \(e\) has edges \(X\setminus e\) of multiplicity \(a_X\), hence degrees \(2l_T\). Delete the double edge at every \(e\subset Q\). The residual links are simple even graphs, omitting the deleted position. A vertex of degree \(2r\) in such a graph needs at least \(3r\) edges by counting the degrees at that vertex and its neighbors. Every triple has two unflagged labels, whose link has at most ten edges. Thus \(l_T\le3\), including when \(2+3(l_T-1)\le10\) comes from deleting a double. A unit pair bounds \(l_T\le2\), and if the triple is outside \(Q\), a unit pair with \(l_T=2\) needs \(b=-2\).

Let \(G\) be the graph of interactions of \(d\). Every supporting quartet is a clique and each positive weight gives an edge. A zero-weight interaction must have \(b=-2\) and the entire link must be the double edge. Call it a **missing pair**. It lies inside \(Q\), avoids the flag, and every triple containing it has half-degree one if inside \(Q\) and zero otherwise. No triple has three zero weights, by \(d(T)\ge-1\). A unit pair in \(Q\) must have \(b=-1\) or \(-2\), since its residual link is nonempty and needs at least three edges.

Remove the universal flag when present. The complementary graph on \(n=16-k\) vertices is triangle-free and has at least 48 or 44 edges respectively, allowing two missing pairs. A shortest odd cycle of length \(r\) is induced. Every exterior vertex sees at most two of its labels, since three or more neighbors would give an odd gap of length at most \(r-4\) and a shorter odd cycle. For \(r\ge7\), Mantel's inequality on the remaining vertices bounds the complementary edge count by
\(r+2(n-r)+\lfloor(n-r)^2/4\rfloor\le45\) or \(39\), respectively. Thus either \(G\) contains an induced pentagon or its complement after removing the flag is bipartite.

## Induced pentagon

Choose a pentagon \(C\) minimizing lexicographically the number of exceptional cycle edges **outside** \(Q\), then \(|C\cap Q|\). Index its vertices modulo five with \(e_i=\{i-1,i\}\), \(H_i=4-b_{e_i}\). A cycle edge of weight zero would give three zero weights with the opposite label. There is no supporting quartet through three cycle vertices. Thus \(d(C)=-4+\sum w_{e_i}\le1\) forces all cycle weights one, and \(H_i\) is the link size. A clique \(Q\) can meet \(C\) in at most an edge.

For each of eleven exterior labels \(j\) use a row of flag \(k_j\), weights \(x_i=w_{ij}\), and half-degrees \(l_i=l_{e_i\cup\{j\}}\). Test every \(S\subseteq C\) by
\[
 \left|-k_j+\sum_{i\in S}(x_i-1)+\sum_{e_i\subseteq S}(1-l_i)\right|\le1.
\]
Use \(k_j\le x_i\le k_j+2\), no two zeros at distance two, and \(0\le l_i\le2\). A zero endpoint forces \(l_i=0\) unless the triple is in \(Q\). The cost \(L=\sum l_i\) satisfies \(\sum x_i\le1+k_j+L\) by taking \(S=C\). Therefore \(L\ge2+k_j\). When all zero contacts with \(C\) are noninteractions, the cost-two rows are exactly the five types \(i\), with unit weights at \(i-1,i,i+1\), unit half-degrees at \(i,i+1\), and zeros elsewhere. This also follows by the row enumeration in [pentagon.py](pentagon.py). Each type \(i\) can replace \(i\) in the pentagon.

Use three modes in that checker.

* **0.** \(C\) avoids \(Q\), or \(C\) meets \(Q\) once and has no missing contact to an outside label. No row is distinguished.
* **1.** \(C\cap Q=\{0\}\) and \(r=1,2\) outside labels have a missing pair to 0. Distinguish exactly those rows. At each, \(x_0=l_0=l_1=0\).
* **2.** \(C\cap Q=\{0,1\}\). Distinguish both remaining labels of \(Q\), so \(r=2\). Require \(l_1\ge1\) there, and \(l_1=1\) when either endpoint weight vanishes. Here \(H_1=5,6\). At size five the residual link is a triangle omitting the doubled position, so the two distinguished values sum to at most three.

In mode 0 put \(r=0\). Among the other \(11-r\) rows let \(n_i\) count types and let \(m=11-r-\sum n_i\) count rows of cost at least three. Let \(q_i=n_{i-1}+n_i\). Then
\[
 22+m\le\sum H_i,\qquad q_i\le H_i\le q_i+m+r+\mathbf1_{H_i=6}
\]
except at the doubled column in mode 2, where \(q_1+2\le H_1\le q_1+m+4\). A simple even link of size at most six has at most one vertex of degree four, by cycle decomposition. The residual doubled-column link has at most four edges.

For two rows use flags \(k',k''\), weights \(x,y\), half-degrees \(l,r'\), mutual weight \(w\), triple half-degrees \(M_i\) with vertex \(i\), and quartet entries \(f_i\) with edge \(e_i\). Every \(S\subseteq C\) requires
\[
 \left|w-1-k'-k''+\sum_{i\in S}(-1+x_i+y_i-M_i)
             +\sum_{e_i\subseteq S}(1-l_i-r'_i+f_i)\right|\le1.
\]
For consecutive counted types 0 and 1 their shared zero at 3 implies \(w>0\). Only \(M_0,M_1,f_1\) can be nonzero. Evaluation with \(S=\{2,3,4\}\) gives \(w\), and adding 0 or 1 gives \(w+1-M_0\) or \(w+1-M_1\). Taking \(S=\{0,1,3\}\) gives \(w-1-M_0-M_1+f_1\). Thus \(w=M_0=M_1=f_1=1\), since counted types cannot form the doubled quartet on a cycle edge. Consequently if \(n_{i-1},n_i>0\) both are at most two. Counts \(2,2\) force a four-cycle saturating the four typed vertices. In a simple link this gives \(H_i=4\). In the doubled column the replacement bound below already forbids \(2,2\).

Let \(s\) count all exceptional cycle edges. Let \(J_i\) indicate an exceptional \(e_i\) outside \(Q\). For a type \(i\) replacement, the two new edges must include at least
\[
 d_i=J_i+J_{i+1}+\mathbf1_{\text{mode 2 and }i\in Q}
\]
exceptional pairs. Indeed the first two terms are removed from the primary objective. In mode 2 replacing a member of \(Q\) also reduces the secondary objective, since both exterior \(Q\) labels are distinguished. Each replacement uses a distinct outside label. Therefore \(R=\sum n_i d_i\le 2-s\), and in mode 1 subtract another \(r\) on the right for the missing pairs.

Enumerate all five cycle coefficients, \(r\), and \(0\le n_i\le6\) subject to these bounds. At mode 0 the twenty records all have \(s=1,R=1,m=4,\sum H_i=26\), a single six-edge link and just one type at that column. All untyped rows cost three. At least one of the four must give a half-degree two in that link. The row must have a unit weight at one endpoint, since two weights at least two violate \(\sum x_i\le4+k_j\). A unit weight here needs another exceptional pair, unavailable since the sole off-cycle exception is already on a typed replacement.

### Remaining row and pair checks

For modes 1 and 2 enumerate the distinguished multisets and the \(m\) further rows by their exact column sums, with at most one flag. Each distinguished row costs at least two, each further row at least three, with remaining excess \(\sum H_i-22-m\). At any recursion stage, \(v\) remaining ordinary rows contribute at most \(v+1\) in each column. A half-degree two outside \(Q\) requires \(H_i=6\) and tags each unit endpoint pair as \(-2\). Also tag every zero contact inside \(Q\). Count a pair once and allow at most \(2-s-R\) tags.

Write \(B_t=2\sum_j x_{jt}-H_t-H_{t+1}=\sum_j(-b_{jt})\) by the vertex identity. With \(P_t\) positive contacts, \(z_t\) missing contacts, and \(F_t\) tags, ordinary pairs and tags give the interval \([2F_t,P_t+z_t+F_t]\). Each further exception expands it by at most one. Bound the sum of distances to these intervals by \(2-s-\sum F_t\), allowing the replacement slots in this bound. In mode 1 place the remaining \(3-r\) exterior members of \(Q\) among labels with \(x_0>0\), taking earlier copies first among equal rows.

Enumerate \(k'+k''\le w\le k'+k''+2\) and apply the two-row formula to all 32 subsets. For triples inside \(Q\) require \(M_i\ge1\), otherwise \(M_i\ge0\). Any zero weight in the triple forces equality to this lower bound. The upper bound is three, lowered to two by a unit weight. Take \(f_i=2\) at the doubled quartet, **including when \(w=0\)**. Else \(f_i=0,1\), permitting one only with \(w,l_i,r'_i>0\). Require \(f_i+f_{i+1}\le2M_i\).

Impose the row sums
\[
 \sum_{j'\ne j}M_{jj',t}=4x_{jt}-b_{jt}-l_{jt}-l_{j,t+1},
 \qquad \sum_{j'\ne j} f_{jj',t}=2l_{jt}.
\]
Use \(-b_{jt}=2\) on tags, zero at other zero weights, \([1,2]\) on unit pairs in \(Q\), and \([-1,2]\) elsewhere. Also sum the first equations over all rows using the exact \(B_t\) and divide by two. Reject empty pair domains or impossible intervals. For a target interval \([p,q]\), a current sum interval \([A,B]\), and a summand ranging over \([x,y]\), keep its values only in \([p-B+y,q-A+x]\). Repeat until stable. For each undoubled column with \(H_i\le5\), its simple link is one cycle. Branch over all cyclic orders on the active rows up to reversal, restrict \(f_i\) accordingly and propagate again.

| Mode | Raw row choices | Count records | Tables | Placements | Initial row intervals pass | Stable | After cycles |
|---|---:|---:|---:|---:|---:|---:|---:|
| 1 | 21 | 370 | 237 | 1,733 | 127 | 8 | 0 |
| 2 | 923 | 347 | 1,855 | 1,855 | 258 | 95 | 0 |

There are 958 raw ordinary row choices. This exhausts the pentagon case.

## Bipartite complement

Write \(A,B\) for the two cliques with \(a\le b\), and \(c\) for the number of edges between them, called crossings. The complement edge count gives \(a\ge4\), and equality requires no crossing, violating connectivity. König's theorem and five-connectivity give a crossing matching of size \(m=5-k\). Otherwise a smaller vertex cover and the flag disconnect the graph.

Write \(f\) for the number of missing pairs, \(p\) for the number of positive exceptional coefficients, and \(I=\sum_e\max(0,w_e-1)\). An edge of crossing degrees \(x,y\) has \(x+y-2+k\) common neighbors. At least four are needed except that a \(+1\) pair can use three, and a missing pair uses at least two. Indeed a positive pair in \(Q\) needs a residual cycle as well as the double. Three common labels could only support a triangle, using the forbidden doubled position. Thus
\[
 m(6-k)-p-2f\le2c,\qquad
 I\le h=70+4k+f-15k-\binom a2-\binom b2-c .
\]
All formulae and the enumeration below are in [bipartite.py](bipartite.py).

### Local degree filter

At an unflagged label \(i\) of graph degree \(D_i\), sum \(2w_e+b_e-1\) over incident graph edges to obtain \(12-D_i\). An ordinary positive edge contributes zero or one plus twice its increments. A \(+1\) pair contributes two plus twice its increments, a positive-weight \(-2\) pair contributes minus one plus twice its increments, and a missing pair contributes minus three. For \(i\in Q\), let \(f_i,p_i\) count incident missing and positive exceptional pairs, \(m_i,x_i\) count incident positive-weight \(-2\) pairs inside and outside \(Q\), and \(I_i\) count incident increments. Thus
\[
 5\le D_i\le12+3f_i-2p_i+m_i+x_i-2I_i.
\]

Suppose \(I_i=0\). From the supporting quartets through \(i\), discard both copies of \(Q\) and delete \(i\) from the others, obtaining a triangle complex. Missing neighbors disappear. The links at the remaining labels are simple even graphs. For neighbors in \(Q\) they have size three or four, and elsewhere three to six. A link vertex of degree at least four would require two incident positive-weight \(-2\) pairs outside \(Q\), since both corresponding links need at least six edges. This uses both exceptions. Then \(f=p=0\), and the two bounds above give only \(k=1,a=7,b=8,c=10,h=0\) (the case \(k=0\) requires at least 15 crossings but permits at most 14). The third pair on that triple is ordinary of weight one, impossible. Therefore all links are disjoint unions of cycles. A split is possible only at a six-edge link consisting of two disjoint triangles.

Split each such vertex into two copies, one per link component. Every edge survives uniquely and neighboring links just relabel that vertex. The two copies cannot be adjacent or have a common neighbor. Now links are cycles and every edge belongs to two faces. A connected component on \(v\) vertices with \(F\) faces has characteristic \(v-F/2\le2\). Indeed over \(\mathbb F_2\) a selection of faces of zero boundary agrees across shared edges, hence throughout by cyclic links and connectivity. The face boundary rank \(F-1\) is at most the edge kernel dimension \(3F/2-v+1\). The degree sum is \(3F\), divisible by six.

With \(s\le x_i\) splits, the vertex count, total characteristic, number of degree-three vertices and number of degree-six vertices respectively are
\[
 D_i-f_i+s,\qquad 3+s,\qquad 3-f_i-m_i+p_i+2s,\qquad x_i-s .
\]
Indeed the face count is \(2(D_i-f_i)-6\). A component of order four is a tetrahedron with distinct labels. It cannot contain all three other \(Q\) labels since their face was deleted. Thus it needs two degree-three labels outside \(Q\), requiring \(p_i+s\ge2\).

Order six cannot have exactly one degree-three vertex. Its degree sum would be 24 with four degree-four vertices and one degree-five vertex. Remove the degree-three vertex and fill its link triangle. This triangle was absent, else its tetrahedron would be an entire component by cyclic links. The remaining graph on five vertices has nine edges. Its two degree-three vertices are nonadjacent, yet both must belong to the added triangle because previously all other vertices had degree at least four.

The functions **components**, **legal** and **deg** enumerate component orders at least four and degree multiplicities from three to six. Require maximum degree below the order, divisibility by six, characteristic at most two and the two special restrictions above. Recursively subtract each component's order, characteristic and counts of threes and sixes from the four totals. Only a zero remainder certifies a possible degree in this relaxation.

### Matching and graph enumeration

Label the four members of \(Q\) in order by side, putting the flag last if it is in \(Q\). Try all side sizes, \(k,f,p,c\) in the stated ranges, and all such placements, keeping the smaller count in \(A\) when the sides have equal size. Record every exceptional pair by its two \(Q\) labels, a single \(Q\) label with an anonymous endpoint, or two anonymous endpoints. Anonymous slots may repeat. Missing pairs require two actual \(Q\) labels. Record up to \(h\) unit increments touching \(Q\) by the same convention, leaving the remainder available outside. A \(+1\) pair inside \(Q\) requires an increment. Check the weight ranges and \(\sum_{e\subset T}w_e\ge2+\sum_{i\in T}k_i\) for each triple in \(Q\), by its positive half-degree. In particular a flag in \(Q\) with no incident increment precludes any missing pair.

For each nonflag \(i\in Q\) choose crossing degree \(X_i\) by subtracting its same-side degree and \(k\) from its possible graph degrees. Require all opposite \(Q\) labels among its neighbors. The following bounds prune these lists.

* On each side add the known crossing degrees and at least one for each of the \(m\) matched labels that cannot be in \(Q\). This cannot exceed \(c\). Combined, all crossings incident with \(Q\) number \(\sum X_i-|Q\cap A||Q\cap B|\). Reserve at least \(\max(0,m-|Q\cap(A\cup B)|)\) others.
* If \(f'\) missing pairs cross and at most \(p'\) positive exceptions could cross, at most \(L=2c+2f'+p'-m(6-k)\) incidences can lie outside the matching labels. Thus \(\sum_i\max(0,X_i-m)\le L\) because each counted edge uses an unmatched label on its opposite side. An internal missing pair must cover the opposite side by its two crossing neighborhoods, since no triple has all weights zero. The opposite side therefore has size at most \(m+L\) and at most the two degrees summed minus the number of opposite \(Q\) labels.
* For a positive crossing internal to \(Q\), subtract from its common-neighbor count each other \(Q\) label with a missing pair to either endpoint. The residual link on the remaining \(v\) labels needs at least three vertices and has capacity \(v\lfloor(v-1)/2\rfloor\) by even degrees. Require space for \(4w_e-b_e-2\), using its minimum when \(b_e\) is unspecified.

Choose the matched \(Q\)-to-\(Q\) edges, the remaining \(Q\) labels matched externally and those unmatched. For an externally matched \(i\), after charging all known exceptions and increments the unallocated amount in \(12-D_i\) is
\[
 C_i=12-D_i+3f_i-2p_i+m_i+x_i-2I_i .
\]
A match to an anonymous label needs degree sum at least \(6-k\), or \(5-k\) if a positive exception can occur there. Without such an exception and with \(C_i=0\), it needs \(7-k\), since an ordinary coefficient zero is then impossible and five or more simple even edges need at least five labels. Increase each lower bound by the number of crossing missing neighbors of \(i\), unavailable for the link although always common neighbors. This bounds the external partner's degree below, also by one. Combine these lower degrees with all \(X_i\). Reserve one on each side per fully anonymous match and a combined \(6-k\) for each, allowing a saving of one for each possible fully anonymous positive exception. Compare side sums with \(c\) and total with \(2c\).

Put matching endpoints first, then unmatched \(Q\) labels. Choose the anonymous matched degrees using the vertex bound \(13-k-\text{side size}+(2-f-p)\) and the opposite size. Sort fully anonymous matches by their degree tuples. Distribute remaining degrees in nondecreasing order to unmatched anonymous labels, omitting isolated ones. Enumerate row subsets of the prescribed sizes including matched positions and every required \(Q\) crossing. For crossings with an anonymous endpoint apply the degree-sum lower bound \(6-k\) with the positive-exception allowance and missing-neighbor adjustment above. Track column sums. Equal-degree unmatched anonymous rows may be ordered lexicographically.

This gives 232 initial cases, 45,296 records before matching roles, 347 after role checks, 1,031 degree lists and 462 crossing matrices, counting repeats. All matrices have \(k=1,a=7,b=8\).

### Mixed quartet test

For each four-clique meeting both sides, excluding \(Q\) and all cliques containing missing pairs, take a binary variable. The sum at every triple meeting both sides must be even, as removing the double preserves parity. At each crossing \(e\) require the variable sum to be \(4w_e-b_e-2\mathbf1_{e\subset Q}\). Inside \(Q\) the weights and exceptions are fixed, with a positive pair requiring residual size at least three. For an anonymous endpoint allow weight one, or two if an increment is available at that slot, ordinary coefficients and any exceptional coefficient recorded for that slot.

For every sum bound keep allowed values between the known ones and the known ones plus the undecided variables. Reject an empty set. If all undecided bits must be zero or must be one, set them. Iterate to stability, then branch on both values of a bit from a constraint with fewest undecided bits. On complete assignments add back the double at all crossings inside \(Q\). From the resulting link size \(H\) recover \(w=\lfloor(H+1)/4\rfloor\) and \(b=4w-H\). Check exceptional and increment multiplicities by slot.

Charge each crossing exactly \(2w+b-1\) at both endpoints. For every unflagged \(Q\) label add the known contributions from exceptions and increments on noncrossings, subtracting any already charged on crossings. This lower bound must not exceed \(12-D_i\). At each unflagged anonymous label take the positive part of its crossing charges minus \(12-D_i\). If \(r\) positive-weight \(-2\) pairs remain off crossings, these deficits have maximum at most \(r\) and sum at most \(2r\).

The 462 matrices give 366 complete supports before multiplicities, 132 after multiplicities, and 34 after charges. In every one, \(p=0\), all available increments are internal to \(Q\), and the mixed triangles at \(u\) after deleting the double are nonempty and connected via shared edges. Their distinct labels therefore stay together in a component after any splits.

### The 34 flag complexes

* **18 supports with one missing pair.** The flag is outside \(Q\) with all its weights one. Its complex has 15 vertices and 22 faces, characteristic four. At most one link through the flag has six edges and all others have four or five. Thus no degree-four link vertex is possible, since it would require two links through the flag of size at least six. A split gives 16 vertices with characteristic five, requiring at least three components. There are only two degree-three vertices. All orders must be at least five, and order five needs two degree-three vertices by degree-sum divisibility. Two such orders are necessary, impossible. Without a split, at least two components of order at least six are required. The mixed triangles already use three labels in \(A\) and four in \(B\). A second component must lie on one side since all mixed triangles are together. Only four labels on either side remain.
* **16 supports with two missing pairs.** The flag is in \(Q\). The missing pairs share a center \(i\) and \(w_{ui}=2\) is the only increased weight at the flag. Delete the double. The link at \(i\) in the flag complex has size six or seven, the other two \(Q\) labels have size three, and all other links have size four or five. Again all links are unions of disjoint cycles. Only \(i\) can split. The mixed triangles use three labels of each side, exclude \(i\), and every edge in them occurs twice among them. Hence they form a whole component, since their links are already closed cycles at each of their unsplit labels. Every remaining component lies entirely on one side. On side \(A\) four labels remain. If none splits this would require a tetrahedron with four degree-three labels, but only two are available. If \(i\) splits on side \(A\), both copies must fit among five vertices. Their disjoint neighborhoods each have at least three members and neither copy neighbors the other, impossible.

These contradictions complete the bipartite branch.

## Replay and scope

Run **bash replay.sh** here, using Python 3.11 or later with assertions. It compares [pentagon.py](pentagon.py), [bipartite.py](bipartite.py) and [controls.py](controls.py) against their logs. The controls derive count vectors by starting with type multiplicities, check that zero contacts can support exactly the required double in test rows, and independently eliminate mixed triple parity over \(\mathbb F_2\) for each supplied graph. Using one bit per free assignment, at most 15 free variables, they recover 366 supports satisfying the crossing domains.

These controls reuse the graph generator. They do not independently certify graph coverage or the pinned input lemmas. The argument excludes all three sign patterns in the stated one-double case. Other quartet patterns and larger excesses are outside its scope.
