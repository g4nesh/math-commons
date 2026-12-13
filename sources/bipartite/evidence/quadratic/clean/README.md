# Strict Parseval excess for the quartic difference

Local computer-assisted proof candidate, 12 December 2026. No priority or
independent-review claim.

**Proposition.** Let the normalized weighted gate in [the heavy-pair
note](../pivot/README.md) have only even ordinary frequencies. On its 16
ordinary bits write \(D=16d=16(g(1,x)-g(0,x))\), with Walsh level sums
\(D_j\). Then
\[
 \mathbb E D^2\ge D_0^2+|D_2|+|D_4|+2.
\]
This rules out all gates whose quartic difference attains the earlier
integer Parseval bound. It does not settle existence. The even assumption
can be arranged when studying existence as in the heavy-pair note.
The proof uses both that note and [the connectivity
note](../extension/README.md).

## 1. A graph and its links

Use \(k,k_i,w_{ij}\) from the heavy-pair note, with \(t=D_0\). Here
\(k\in\{0,1\}\), and the initial eight-layer profile test there gives
\(-2\le t\le6\) for \(k=0\), \(0\le t\le5\) for \(k=1\).
Thus \(D_2=-32-4k-2t<0,\ D_4=48+4k+t>0\).
Suppose the proposition fails. The excess is an even nonnegative integer
since each summand \(v^2\pm v\) has this property. It must be zero, so
\[
 b_{ij}=\widehat D_{\{i,j\}}\in\{0,-1\},\qquad
 a_Q=\widehat D_Q\in\{0,1\}\quad(|Q|=4).
\]
Write \(l_T=\tfrac12\sum_{Q\supset T}a_Q\) for \(|T|=3\).
By expanding the characters, these are integers and
\[
 d(X)=1-\sum_{i\in X}(1+k_i)+\sum_{ij\subset X}w_{ij}
             -\sum_{T\subseteq X}l_T+\sum_{Q\subseteq X}a_Q,
 \qquad \sum_{Q\supset ij}a_Q=4w_{ij}-b_{ij}.
\]
Here and below each sum runs over distinct subsets of the indicated size,
including equality. We have \(0\le w_{ij}=1+k_i+k_j+d(\{i,j\})\).

For a pair \(ij\), its link is the simple graph on remaining vertices
with edges \(ab\) for \(a_{\{i,j,a,b\}}=1\). Its vertex degrees are
\(2l_{\{i,j,a\}}\), all even. If \(w_{ij}=0\), the link has at most
one edge and hence is empty. Therefore no monomial of \(d\) contains
the pair. If \(w_{ij}>0\) then the quadratic monomial itself occurs.
The graph \(G\) defined by \(w_{ij}>0\) is thus the interaction graph
of the connectivity note. It is 5-vertex-connected. Every contributing
quartet forms a clique of \(G\). Every edge of \(G\) has at least
four common neighbors, since its link has at least four edges.
When \(w_{ij}=1\), the link consists of a four- or five-cycle and
isolated vertices, by even degrees and simplicity.

If \(k=1\), the exceptional coordinate \(u\) is universal in \(G\)
since \(w_{ui}\ge1\). Write \(J\) for the graph on the other
\(n=16-k\) vertices, and \(F\) for its complement. Three independent
vertices in \(J\) would give \(d=-2\). Thus \(F\) is triangle-free.
From the displayed incidence formula,
\[
 \sum w_{ij}=(D_2+6D_4)/4=64+5k+t .
\]
Subtract at least 15 when \(k=1\) to get
\[
 \begin{array}{c|cc}
 n& e(J)\text{ at most}& e(F)\text{ at least}\\\hline
 16&70&50\\15&59&46
 \end{array}
\]

## 2. Exclude an odd cycle in the complement

If \(F\) has a shortest odd cycle of length \(r\), it is induced.
Every outside vertex has at most two neighbors on that cycle. Indeed,
three or more neighbors would split the cycle into gaps of length at
least two, one of them odd and at most \(r-4\). That gap and the outside
vertex give a shorter odd cycle. By Mantel's bound on the other vertices,
\[
 e(F)\le r+2(n-r)+\lfloor(n-r)^2/4\rfloor.
\]
For \(r\ge7\) this is too small in both cases. A five-cycle in \(F\)
induces another five-cycle \(C\) in \(G\). Index the latter cyclically
by \(\mathbb Z/5\), with edge \(e_i=\{i-1,i\}\).
No three vertices of \(C\) are in a contributing quartet. Thus
\(d(C)=1-5+\sum_{i}w_{e_i}\le1\) forces every cycle weight to be one.

For each of the eleven outside vertices \(j\), let \(w_i=w_{ij}\)
and \(l_i=l_{e_i\cup\{j\}}\). Then
\[
 k_j\le w_i\le k_j+2,\quad 0\le l_i\le2,\quad
 l_i=0\ \text{if}\ w_{i-1}w_i=0 .
\]
Each link on \(e_i\) has four or five edges, giving the bound on
\(l_i\). On every \(U\subseteq C\) we have
\[
 \left|-k_j+\sum_{i\in U}(w_i-1)+
            \sum_{e_i\subseteq U}(1-l_i)\right|\le1
\]
by evaluating \(d(U\cup\{j\})\). The small integer enumeration
units in check.py leaves 306 possible patterns at \(k_j=0\) and
652 at \(k_j=1\). Every pattern has \(\sum l_i\ge3\) except the
following five, called types \(s\) for \(s\in\mathbb Z/5\).
They have \(k_j=0\), \(w_i=1\) on \(s-1,s,s+1\) and zero elsewhere,
and \(l_i=1\) on \(s,s+1\) and zero elsewhere.

Suppose two distinct vertices \(j,j'\) have consecutive types 0 and 1,
after rotation. Write their patterns as \(w_i,l_i\) and \(w'_i,l'_i\),
and use
\(v=w_{jj'},\ m_i=l_{\{i,j,j'\}},\
f_i=a_{e_i\cup\{j,j'\}}\).
Then \(0\le v\le2\), \(0\le m_i\le2\), and \(f_i\in\{0,1\}\).
Indeed \(m_i>0\) requires \(w_iw'_iv>0\) and the link of the weight-one
edge \(ij\) then gives the bound. Also \(f_i>0\) requires
\(l_il'_iv>0\), and \(f_i+f_{i+1}\le2m_i\). Evaluate
\(d(U\cup\{j,j'\})\) to require
\[
 \left|v-1+\sum_{i\in U}(-1+w_i+w'_i-m_i)
  +\sum_{e_i\subseteq U}(1-l_i-l'_i+f_i)\right|\le1
\]
for each \(U\). The enumeration pair in default.py gives a single
solution with \(v=1,\ m=(1,1,0,0,0),\ f=(0,1,0,0,0)\).
Thus all pairs of consecutive types \(i-1,i\) contribute edges
to the link of \(e_i\).

Write \(n_s\) for the five type counts and \(m=11-\sum n_s\) for
the remaining vertices. Put \(q_i=n_{i-1}+n_i\).
In the link of \(e_i\), exactly \(q_i\) vertices among the five
types occur and all have degree two. Consequently \(q_i\le5\)
and \(q_i+m\ge4\). If both \(n_{i-1},n_i\) are nonzero, neither
can exceed two by the preceding paragraph. If both are two the
link already contains a four-cycle, so has exactly four edges.
The same holds if \(q_i+m=4\).
Let \(h\) count indices satisfying at least one of these two conditions.
Summing link edge counts gives
\[
 2\sum n_s+3m\le25-h.
\]
The loop capacity in check.py enumerates \(0\le n_s\le5\).
With \(m\ge0\), the loose bound \(2\sum n_s+3m\le25\) and the other
stated constraints, 41 tuples remain. All violate the final inequality.
The positive margins 1, 2 and 3 occur 20, 15 and 6 times respectively.
Thus \(F\) is bipartite.

## 3. A matching leaves an equality case

Split \(J\) into two cliques \(A,B\) using that bipartition.
Each has at least five vertices by the edge lower bound for \(F\).
Let \(p=5-k\). The bipartite graph of crossing edges has a matching
of size at least \(p\), by König's matching theorem. Indeed deleting
a smaller vertex cover and any exceptional coordinate would disconnect
\(G\) by deleting fewer than five vertices. For each crossing edge,
the two endpoint crossing degrees sum to at least \(6-k\). The
common neighbors in \(J\) are exactly the other crossing neighbors
of its endpoints and there are at least \(4-k\) of them.
Summing over \(p\) matched edges counts each crossing edge at most
twice. Thus the number of crossing edges is at least
\((5-k)(6-k)/2\).

At \(k=0\) this requires 15 edges but the cliques account for at
least 56 edges out of 70. At \(k=1\) it requires ten and the cliques
account for at least 49 out of 59. Hence the latter case is equality,
with clique sizes 7 and 8 and every graph edge of weight one,
including every edge to \(u\). Fix a matching of size four. Every
crossing edge has both endpoints among its eight vertices. Each of
the four matched pairs has exactly four common neighbors in \(G\),
including \(u\). Its link must use all four, so each matched pair
appears alongside \(u\) in a contributing quartet.

## 4. The link of the exceptional vertex

Form a two-dimensional simplicial complex on the 15 vertices of \(J\)
whose triangular faces are \(Q\setminus\{u\}\) for all \(a_Q=1\)
with \(u\in Q\), including their edges. At every vertex \(i\) its
link is exactly the four- or five-cycle of the pair \(ui\), ignoring
isolated vertices. Thus every vertex occurs, has degree four or five,
and every edge lies on exactly two triangles. By the incidence
formulas in Section 3 of the heavy-pair note,
\[
 y_u=24-2\sum_{j\ne u}w_{uj}=-6,\qquad D_{4,u}=16-y_u=22 .
\]
There are 22 triangles, 33 edges and 15 vertices, giving total
Euler characteristic four.

Every connected component has Euler characteristic at most two.
For an elementary verification over \(\mathbb F_2\), the triangle-edge
boundary map in a component has kernel consisting just of the zero
chain and the sum of all triangles. Indeed selection must agree across
each shared edge, and the triangles at every vertex are cyclically
connected by shared edges, hence all triangles in the component are
so connected. The edge-vertex boundary map has rank \(V-1\) by
connectivity, and its kernel contains every triangle boundary. Thus
\(T-1\le E-V+1\) for triangle, edge and vertex counts \(T,E,V\).
Every component has at least six vertices by minimum degree four,
since five would require ten edges, incompatible with \(3T=2E\).
There are exactly two components, each with at most nine vertices.

Each unmatched vertex in \(A\) has all its complex neighbors in
\(A\), so its component contains at least five vertices of \(A\).
The same holds in \(B\). There are three unmatched vertices of
\(A\) and four of \(B\). A component cannot contain both kinds, as
that would require at least ten vertices. Each matched pair is an
edge of the complex by Section 3. Thus each component consists of
unmatched vertices on one side and \(j\) whole matched pairs for
some \(j>0\). A matched vertex on the opposite side cannot meet any
of those unmatched vertices. Its degree is at most \(2j-1\), so
\(j\ge3\). The two components would require at least six matched
pairs in total, contradicting the four available.

## Replay

Run sh replay.sh with Python 3.10+ and assertions enabled.
The local files check.py, default.py and receipt.txt check the
five-cycle enumerations, arithmetic and controls. The nonconsecutive
type test has more than one possible continuation, and a triangular
ten-edge example attains the crossing bound alone. The heavy-pair and
connectivity claims have their separate replays in the linked notes.
