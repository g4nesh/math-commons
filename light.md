# Degree restriction for a light member of the double

The [source note](sources/proof.md) treats a different exceptional set. We give the argument for the mixed signs here. Use the letter \(P\) for the doubled quartet. At \(i\in P\setminus Q\) there is **no** negative quartet through \(i\), so none appears in any of the links used below. Call \(i\) light if every positive incident weight is one.

At an unflagged label \(i\) of graph degree \(D_i\), sum \(2w_e+b_e-1\) over incident graph edges to obtain \(12-D_i\). An ordinary positive edge contributes zero or one plus twice its increments. A \(+1\) pair contributes two plus twice its increments, a positive-weight \(-2\) pair contributes minus one plus twice its increments, and a missing pair contributes minus three. For \(i\in P\setminus Q\), let \(f_i,p_i\) count incident missing and positive exceptional pairs, \(m_i,x_i\) count incident positive-weight \(-2\) pairs inside and outside \(P\), and \(I_i\) count incident increments. Thus
\[
 5\le D_i\le12+3f_i-2p_i+m_i+x_i-2I_i.
\]

Suppose \(I_i=0\). From the supporting quartets through \(i\), discard both copies of \(P\) and delete \(i\) from the others, obtaining a triangle complex. Missing neighbors disappear. The links at the remaining labels are simple even graphs. For neighbors in \(P\) they have size three or four, and elsewhere three to six. A link vertex of degree at least four would require two incident positive-weight \(-2\) pairs outside \(P\), since both corresponding links need at least six edges. This is impossible with just one exceptional pair. Therefore all links are disjoint unions of cycles. A split is possible only at a six-edge link consisting of two disjoint triangles.

Split each such vertex into two copies, one per link component. Every edge survives uniquely and neighboring links just relabel that vertex. The two copies cannot be adjacent or have a common neighbor. Now links are cycles and every edge belongs to two faces. A connected component on \(v\) vertices with \(F\) faces has characteristic \(v-F/2\le2\). Indeed over \(\mathbb F_2\) a selection of faces of zero boundary agrees across shared edges, hence throughout by cyclic links and connectivity. The face boundary rank \(F-1\) is at most the edge kernel dimension \(3F/2-v+1\). The degree sum is \(3F\), divisible by six.

With \(s\le x_i\) splits, the vertex count, total characteristic, number of degree-three vertices and number of degree-six vertices respectively are
\[
 D_i-f_i+s,\qquad 3+s,\qquad 3-f_i-m_i+p_i+2s,\qquad x_i-s .
\]
Indeed the face count is \(2(D_i-f_i)-6\). A component of order four is a tetrahedron with distinct labels. It cannot contain all three other \(P\) labels since their face was deleted. Thus it needs two degree-three labels outside \(P\), requiring \(p_i+s\ge2\).

Order six cannot have exactly one degree-three vertex. Its degree sum would be 24 with four degree-four vertices and one degree-five vertex. Remove the degree-three vertex and fill its link triangle. This triangle was absent, else its tetrahedron would be an entire component by cyclic links. The remaining graph on five vertices has nine edges. Its two degree-three vertices are nonadjacent, yet both must belong to the added triangle because previously all other vertices had degree at least four.

The functions **components**, **legal** and **deg** enumerate component orders at least four and degree multiplicities from three to six. Require maximum degree below the order, divisibility by six, characteristic at most two and the two special restrictions above. Recursively subtract each component's order, characteristic and counts of threes and sixes from the four totals. Only a zero remainder certifies a possible degree in this relaxation.

For the one exceptional pair the [local control](controls.py) calls the three functions in [the source](sources/bipartite.py) with the following arguments. The \(-2\) positions counted by \(m,x\) have positive weight.

| \((f,p,m,x)\) | Allowed \(D_i\) in this relaxation |
|---|---|
| 0000 | 12 |
| 1000 | 12 to 15 |
| 0100 | none |
| 0010 | 11 to 13 |
| 0001 | 10 to 13 |

No other part of the old sign calculation enters this filter.

If \(i\) is instead the flag and light, it has 15 positive interactions and the residual complex has \(2\cdot15-8-2=20\) faces. No tetrahedron is possible by the same argument. Without splitting the total characteristic is five, so the components must have orders \(5,5,5\). Each needs two degree-three vertices by divisibility of the degree sum by six, while there are at most four. With a split, there are 16 vertices and characteristic six, hence orders \(5,5,6\). The split uses the sole exception outside \(P\), and there are exactly five degree-three vertices. This would put exactly one in the component of order six, already excluded. A flag in \(P\setminus Q\) therefore needs an increment.
