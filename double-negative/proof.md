# Two negative quartets and one exceptional pair

Assume the normalized Boolean gate with one bit of weight two, sixteen ordinary bits, weighted multilinear degree at most six, zero at the origin, one at every singleton and invariance under simultaneous complementation of the ordinary bits. Use uniform Walsh coefficients of \(16d\), with \(d=g(1,\cdot)-g(0,\cdot)\). Assume two distinct quartets \(Q,P\) have coefficient \(-1\), all others 0 or 1, and a single exceptional pair has coefficient \(+1\) or \(-2\), all others 0 or \(-1\). This is a partial nonbipartite reduction at excess six.

## Starting facts

Use the pinned **pivot** and **nine-block** results in [SOURCE](SOURCE). The flag count \(k=\sum_i k_i\), \(k_i=-d(i)\), is at most one. Write \(b_e\) for pair coefficients and \(a_X\) for quartet coefficients. For pairs \(e\), triples \(T\), quartets \(X\), Walsh substitution gives
\[
 d(S)=1-\sum_{i\in S}(1+k_i)+\sum_{e\subseteq S}w_e-\sum_{T\subseteq S}l_T+\sum_{X\subseteq S}a_X\in\{-1,0,1\}.
\]
Here \(w_{ij}=1+k_i+k_j+d(ij)\), \(2l_T=\sum_{X\supset T}a_X\), and half-degrees are integral by multilinear inversion. The usual incidence equations are
\[
 \sum_{T\supset e}l_T=\sum_{X\supset e}a_X=4w_e-b_e,\quad
 \sum_{e\ni i}(2w_e+b_e)=12(1+k_i),\quad
 \sum_e w_e=64+5k+D_0\le70+4k.
\]
The full interaction graph \(G\) has all positive pairs and every supporting quartet as a clique. It has minimum degree six. If \(i\) has degree six then \(k=0\), all its incident weights are positive and its nine nonneighbors form a clique. Two neighbors \(j,r\) nonadjacent to each other would give \(d(jr)=-1\) but \(d(ijr)\ge0\), forbidden by the nine-block restriction at \(T=\{j,r\}, X=\{i\}\). So the complement is bipartite in this case. Below assume a nonbipartite complement, hence minimum degree seven.

The link at \(e\) is a simple even graph on the other labels of supporting quartets, of unsigned size \(4w_e-b_e+2n_e\) with \(n_e\) the number of negatives through the pair. An active link has at least three edges and a vertex of degree \(2r\) requires at least \(3r\) edges. Its degree at a triple equals twice the signed half-degree plus twice the number of negatives through that triple. A zero-weight interaction, called a missing pair, therefore belongs to at least one negative. The only possible triple with three zero weights lies in both negatives and has signed half-degree \(-1\), by the triple value. This possibility is retained. In particular the complement of \(G\) is triangle-free.

## Global edge bound

Let \(F\) be the missing pairs, \(z=|F|,\ I=\sum_e\max(0,w_e-1)\), and \(\delta=|E(G)|-70-4k\le z-I\). Then **\(\delta\le6\)** even without the nonbipartite hypothesis.

Delete the exceptional pair from \(F\) if present. At a label \(i\in Q\setminus P\) incident to two remaining missing pairs inside \(Q\), both their links must be triangles. Indeed each has just one negative and ordinary coefficient. Each triangle has two positive edges to a witness outside \(Q\). The two witnesses coincide because the triple formed by the two pairs has the same unique positive extension. The link at the pair \(ir\) to the witness contains the triangle on \(Q\setminus\{i\}\). The pair \(ir\) belongs to neither negative. An ordinary unit pair would have four or five edges, impossible since deleting the triangle leaves one or two edges of an even simple graph. Thus \(ir\) needs an increase or the exceptional pair.

If \(x\) labels in \(Q\setminus P\) qualify, all use the same witness. Two such labels are either joined by a remaining missing pair, or both adjacent by such pairs to the other two labels. In the latter case the two missing links to a common neighbor have the same positive extension on their common triple. Define \(y\) analogously for \(P\setminus Q\). The two lists of forced pairs overlap at most once, giving
\[
 I\ge x+y-\mathbf1_{xy>0}-\mathbf1_{\text{exception outside }F}.
\]
The **records** and **cost** routines in [seven.py](seven.py) try all overlaps and all subsets of the pair union of size at least five, allowing the exception outside or at any missing pair. Reject triangles except on the shared triple. A triangle there gives \(z\le5\), since each exclusive label may miss to at most one member of the triple. For the other masks the maximum of \(z\) minus the increase lower bound is six at each overlap.

## Shortest odd cycle

Remove the universal flag. On \(n=16-k\) labels the complement \(H\) has at least \(44-4k\) edges. A shortest odd cycle of length \(r\) is induced. An exterior label sees at most two cycle labels, since three would give an odd gap at most \(r-4\) and a shorter odd cycle. Thus Mantel's bound gives \(r+2(n-r)+\lfloor(n-r)^2/4\rfloor\) edges at most. For \(r\ge7\) only \(r=7,k=0\) remains, with 44 or 45 edges. A label seeing two cycle vertices sees them at distance two. The nine exterior vertices induce at least 19 edges and must be bipartite by the same shortest-odd-cycle bound.

The routine **graphs** chooses the exterior bipartition and positions of missing edges of its complete bipartite matrix. At most one edge is missing. Put equal-neighborhood labels together and order their cycle-neighbor masks numerically. Use the lexicographically least mask sequence under rotations and reflections of the cycle and these tied permutations. In partial graphs require degrees at most eight, no triangle and no edge between two labels reachable from the same label by two steps, which would give an odd closed walk of length five. This gives 55 graphs counting repeats.

For each interaction delete labels of degree below two from the induced graph of common neighbors until stable. The remainder contains its entire active link. Fewer than three labels is impossible. At three a positive pair requires coefficient \(+1\), and so does a shared missing pair. At four or fewer a positive pair cannot be in a negative and has vertex charge \(2w+b-1\ge1\). A missing pair requires disjoint \(H\)-neighborhoods since a common nonneighbor would give an impossible zero triple outside the shared clique.

Precharge one at each endpoint of interactions with at most four available labels. At a label of degree \(D\) compare the sum to \(12-D\). Each possible missing pair can relieve up to three units allowing for removal of the precharge, with at most one further unit globally per vertex from the exceptional coefficient. Nine graphs survive. Since \(\delta\ge5\), both negatives contain missing pairs, as a single negative covers at most four without a zero triangle, and a zero triangle would already require both. Enumerate the two cliques and all eligible missing masks, requiring the negative pairs of available size at most four to be missing. Check the preceding increase bound. Remove the provisional charges on missing pairs and allow two units of credit per missing incidence. Remaining positive deficits must have maximum at most one and sum at most two. If a three-label link already forces the positive exception, no deficit is allowed and its positive-weight endpoints need one more charge beyond the precharge. Two incident missing pairs require their opposite pair to interact. Two or more exclusive missing pairs in one negative require a common-neighbor candidate for that negative, as at least one such pair is ordinary.

The 125 remaining placements all have overlap at most one and increase budget \(z-\delta\le1\). Enumerate the positive edges completing each missing link. They form a two-edge path between the negative endpoints, or a three-edge path when this is the exceptional \(-2\) pair. All quartets must be cliques and agree exactly on every missing link. This gives 381 consistent extensions. For every positive edge with \(h\) available labels try weights one up to one plus the remaining budget and all permitted coefficients. Require unsigned size at most \(h\lfloor(h-1)/2\rfloor\). After all forced quartet positions the remainder must cover every odd-degree label with at most two per edge, and if already even cannot have size one or two. Summed minimum increments and exception counts leave 37 extensions. Fix the exceptional location, retaining either sign when available, and recompute the minimum total increments and minimum incident charges. A missing pair contributes \(-2\), or \(-3\) on a square. No choice respects both the budget and all \(12-D\) upper bounds. This excludes length seven.

## Pentagon reduction

There is now an induced pentagon \(C\) in the interaction graph, since the complement of a pentagon is again a pentagon. Choose one minimizing lexicographically

1. the number \(s\) of exceptional cycle edges,
2. the number of negative quartets meeting the cycle in an edge,
3. the sum of their intersection sizes, meaning \(|Q\cap C|+|P\cap C|\).

The calculation below forces **each negative to meet this selected pentagon in a singleton**. This statement concerns a minimizing cycle, with no restriction asserted on other induced cycles.

Identify cycle labels modulo five and set \(e_i=\{i-1,i\}\). No flag lies on the cycle. A zero cycle weight would give a zero triple with the opposite vertex, impossible since that triple is not a clique. Supporting quartets meet the cycle in at most an edge. Hence \(d(C)=-4+\sum_i w_{e_i}\le1\) forces all cycle weights one. Put \(H_i=4-b_{e_i}\). Try all \(H_i\in\{3,4,5,6\}\) with at most one 3 or 6. The off-cycle exceptional budget is \(p=1-s\).

The [row generator](rows.py) uses membership masks, bit 1 for \(Q\) and bit 2 for \(P\). Write \(G_i\) for each cycle mask. Take all intersection patterns up to the dihedral group and interchanging negatives. For each pattern take the column lists \(H\) up to its stabilizer. For negatives meeting the cycle assign their outside memberships on eleven rows, trying every overlap giving total intersection size at most three between the two quartets. Negative quartets disjoint from \(C\) can be ignored in these assignments. In all bounds on the number of negatives through an exterior pair, add their number as possible extra memberships. This only relaxes pair-link constraints. They have no effect on any triple or quartet meeting the cycle.

### Rows and contacts

A row \(j\) has active membership mask \(m\), flag \(k'\), weights \(x_i=w_{ij}\) and signed half-degrees \(l_i=l_{e_i\cup\{j\}}\). Enumerate \(k'\le x_i\le k'+2\). Forbid two zeros at distance two because they give a zero triple outside a clique. Test every \(S\subseteq C\) by
\[
 \left|-k'+\sum_{i\in S}(x_i-1)+\sum_{e_i\subseteq S}(1-l_i)\right|\le1.
\]
Its cost \(L=\sum l_i\) satisfies \(\sum x_i\le L+1+k'\) by taking \(S=C\), so \(L\ge 2+k'\). Each column must total \(H_i\), giving \(22\le\sum H_i\le26\), hence \(L\le6\).

For any triple of signed half-degree \(l\) in \(d_-\) negatives and any of its pairs of weight \(w\) in \(n\) negatives use
\[
 l\ge-\mathbf1_{d_-=2},\qquad
 3(l+d_-)\le4w-b+2n.
\]
This follows by the degree bound on a simple even link and the need for even unsigned incidence. Noninteractions force zero. A column link has at most ten edges so \(l_i+d_-\le3\). If the displayed test requires \(b=-2\) on a contact, charge that position against the exceptional budget.

A missing cycle contact belonging to one negative has a triangle or square as link. Its signed half-degree is zero at each endpoint of the negative link edge, one at other active vertices and zero elsewhere. The two neighboring cycle labels are nonadjacent, so at most one has positive signed half-degree. Indeed a square's two interior path labels are adjacent. When one has positive half-degree while the opposite neighbor belongs to the same negative, a triangle would require those neighbors adjacent. Charge a square then.

An exterior label can replace vertex \(i\) if it sees \(i\pm1\) and misses \(i\pm2\) in \(G\). Contact is determined by positive weight or a common negative. The new pair positions need at least as many exceptions as the removed edges. Require one extra if the second objective decreases, or if it ties and the third decreases. The second-objective change uses the membership counts shared with the two neighbors. A disjoint negative cannot create an edge intersection by one replacement. For the third comparison require both memberships to be tracked. Take the maximum row requirement over replacements, including forced positions outside the two new pairs, and sum over rows.

### Pair options and exact tests

For exterior rows with data \(k',x,l\) and \(k'',y,r\), let \(v\) be the mutual weight, \(M_i\) their signed half-degree with \(i\), and \(f_i\) their quartet coefficient with \(e_i\). Enumerate \(k'+k''\le v\le k'+k''+2\). Test all subsets by
\[
 \left|v-1-k'-k''+\sum_{i\in S}(x_i+y_i-1-M_i)
          +\sum_{e_i\subseteq S}(1-l_i-r_i+f_i)\right|\le1 .
\]
Use the triple bounds above, including \(M_i+d_-\le4\) since some pair is unflagged and has unsigned size at most 14. Fix each prescribed negative \(f_i=-1\). Other entries are binary, permitting one only at possible interactions and with both unsigned column degrees positive. The quantity \(2M_i-f_i-f_{i+1}\) plus the number of singleton-meeting negative quartets through that triple must be nonnegative, and zero on any noninteraction.

Each option tracks necessary exceptions from the unsigned bounds. If the row has an exclusive missing contact to \(i\) and positive half-degree at an adjacent column, an ordinary missing link requires the neighboring cycle label to be the triangle witness. This forces \(M_i=0\) and the corresponding column entry with the second row equals one exactly if the second row belongs to that negative. Violations require the square exception. Reject options requiring two distinct exceptions.

The [C++ checker](pentagon.cpp) groups rows by signed vector \(l\). It enumerates multisets of vectors of cost above two totaling excess \(\sum H_i-22\), then multisets of cost-two vectors completing all columns. A partial column remainder below minus one is impossible since only one shared triple could contribute a negative entry. For each vector multiset assign the actual rows with the required membership counts and at most one flag, sorting repeated vectors by row ID. Check the column capacity \(a\lfloor(a-1)/2\rfloor\) at \(a\) active labels against unsigned size. Reject empty pair domains and overspent positive incidences as assignments grow.

At cycle vertex \(i\) the required exterior charge sum is
\[
 B_i=2\sum_j x_{ji}-H_i-H_{i+1}=\sum_j c_{ji},\qquad c_{ji}=-b_{ji}.
\]
At least five exterior contacts must interact by minimum degree. Ordinary charge lies between the count of exclusive missing contacts and the number of interacting contacts. The sum of distances of \(B_i\) from these intervals is at most \(p\). Use \(c\in\{-1,0,1,2\}\), fixing noninteractions to zero and restricting exclusive missing contacts to one or two. Require the charge sums, replacement requirements, exceptional budget and total weight bound. Impose
\[
 \sum_{j'\ne j} f_{jj',i}=2l_{ji},\qquad
 \sum_{j'\ne j} M_{jj',i}=4x_{ji}+c_{ji}-l_{ji}-l_{j,i+1}.
\]
The early interval pass also discards options requiring an exception outside a row already exhausting the budget. At an ordinary unit pair outside both negatives every signed half-degree is at most one, and a larger value requires the exceptional slot.

For every cycle vertex \(i\) and triple of exterior rows take a binary variable for the positive quartet, omitting prescribed negatives. From signed incidence subtract the adjacent cycle columns. The positive variable totals overall at \(i\), through an exterior pair, and through an exterior row are respectively
\[
 B_i+\delta,\qquad 2M_i-f_i-f_{i+1}+\delta,\qquad
 4x_{ji}+c_{ji}-2l_{ji}-2l_{j,i+1}+\delta .
\]
Here each \(\delta\) counts omitted singleton-meeting negatives incident with the specified labels. Omit positive variables through a pair whose required positive total can never be positive.

For any sum interval, delete an option only if its contribution together with the remaining lower and upper sums cannot reach the interval. Repeat to stability. Branch on both binary values of an undecided \(f\) position, choosing a column with fewest undecided entries. A consistent node with all such entries fixed or depth 55 would count as unresolved. There are none for the following nine modes.

| Mode | Cycle masks | Relative placement |
|---|---|---|
| 0 | 00000 | neither meets |
| 1 | 20000 | one singleton |
| 2 | 22000 | one edge |
| 5 | 32000 | singleton on the edge |
| 7 | 12200 | singleton adjacent to the edge |
| 8 | 10220 | singleton opposite the edge |
| 9 | 33000 | coincident edges |
| 10 | 13200 | adjacent edges |
| 11 | 11220 | disjoint edges |

**Open here.** Modes 3, 4 and 6, masks 30000, 12000 and 10200, allow both singleton meetings on the same label, adjacent labels or distance-two labels. No conclusion is drawn for them by this pentagon calculation. The bipartite branch is separate.

## Replay

From this directory use **bash replay.sh checks**, **bash replay.sh main** and **bash replay.sh mode8**. Python 3.11 or later and GNU C++17 with assertions are required. The logs give exact stage counts. The controls check all 121 ordered intersection placements and 131 column vectors before symmetry, test a signed shared row against a nonshared control, and enumerate short even graphs independently. These controls do not independently reimplement the entire checker. The finite-domain propagation adapts the preceding private one-negative checker, with the two-negative constraints derived above.
