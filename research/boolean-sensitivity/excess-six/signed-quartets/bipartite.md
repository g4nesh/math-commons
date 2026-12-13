# Bipartite complement

Use the [hypotheses and notation](README.md). The proof consists of necessary tests in [bipartite.cpp](bipartite.cpp). The five arguments are the flag count, two inclusive bounds on \(g=\delta\), the indicator for two negatives, and a restriction code. Code 0 allows every overlap, code 1 requires overlap three, and code 2 further requires a missing triangle on the shared triple. Exceptional pair signs are tried together.

| Logs in [logs/](logs/) | Quartet signs | Flag | \(g\) tested | Restriction |
|---|---|---|---|---|
| m0 | mixed | 0 | through 4 | none |
| m1, m13, m14 | mixed | 1 | through 2, then 3 and 4 | none |
| n0 | both negative | 0 | through 2 | none |
| n1 | both negative | 1 | through 1 | none |
| overlap | both negative | 1 | 2 | overlap three |
| t0 | both negative | 0 | 3 to 5 | missing triangle |
| t1 | both negative | 1 | 2 to 5 | missing triangle |

In particular, these ranges exhaust the mixed case. In the two-negative case a missing triangle is covered by the two unrestricted ranges and the last two rows, because \(z\le5\) for such a triangle. The two exclusive labels can each have at most one additional missing pair to the triple.

## Graphs

The unflagged labels admit a partition into cliques \(A,B\) of sizes \(a\le b\). Let \(c\) be the number of crossing edges. Set
\[
 s=5-k,\quad g=\binom a2+\binom b2+c+15k-70-4k,\qquad I\le z-g.
\]
The clique count excludes \(a\le3\) even at \(g=6\). If \(a=4\), minimum degree \(6+k\) requires at least 12 crossings, exceeding the budget. By König's theorem the crossings contain a matching of size \(s\), since any smaller cover together with the flag would disconnect the full graph.

At crossing degrees \(x,y\) there are \(x+y-2+k\) common neighbors. A positive interaction needs at least four common neighbors except that \(b_e=+1\) can use three. Indeed a link with a double and positive weight has a nonempty even remainder, and a triangle on just three available labels would reuse the deleted edge. The same holds if a negative is also present. A missing pair needs at least three except that a lone double uses two and consumes the exception.

Thus the degrees of the matched endpoints sum to at least \(s(s+1)-5\) with two negatives. Each negative can account for at most two disjoint missing pairs, and the positive exception can save one. In the mixed case at most four are saved, allowing two for a lone double instead of one for a positive exception. Both bounds give \(c\ge s(s+1)/2-2\) by parity of \(2c\). Substitution shows \(g\ge-2\). These bounds also give \(b\le10\) in the tested ranges.

Enumerate nonincreasing positive degree lists on each side, appending zeroes. The first \(s\) entries of both lists together sum to at least \(s(s+1)-4-\mathbf1_{\text{two negatives}}\). Order the two lists when \(a=b\). Check that even the smallest positive degree on either side can meet a label of maximum opposite degree under the common-neighbor bound.

The function **extend** places one binary row at a time. Columns must achieve the prescribed degrees with remaining rows. Columns tied in degree and prior entries put ones first. Rows tied in degree decrease lexicographically. These conditions hold simultaneously for a lexicographically greatest matrix within tied permutations. The function **matching** directly checks the required matching. Repeatedly delete common neighbors of degree below two in the graph they induce. Every vertex of the residual simple even link survives this pruning. Before pruning, at most nine crossings can have at most three common neighbors for two negatives (at most four missing pairs per quartet and a possible \(+1\)). In the mixed case this is at most five, since a fifth missing pair would use the exception. After pruning we allow up to nine small cores in either case. A core below three requires a missing double, so at most one is possible. A crossing outside both quartets on a core of size three needs \(+1\).

## Placing quartets and missing pairs

Try all ordered pairs of distinct four-cliques \(Q,P\), including cliques through the flag. Within either side permute labels with equal closed neighborhoods to put members of \(Q\) first, then within each membership class put members of \(P\) first. For two negatives discard the reverse numerical order only when \(P\) too is already initial in each group. In that case the swapped roles satisfy the same ordering constraints.

A missing pair avoids the flag, and the union of its open neighborhoods must be the whole graph. A common nonneighbor would create a zero triple outside a clique, impossible even with two negatives. Try all subsets of eligible pairs with \(z\ge g\). Any zero triangle must be exactly the shared triple of two negatives. This also gives the bound of four missing edges per negative, including overlap three. No missing pair can be in both quartets with mixed signs. Require a crossing with a negative but no double and core below five to be missing, as a positive pair there needs at least five edges and an even graph on at most four labels has at most four. For a crossing in the double require a missing pair if there are fewer than four common neighbors before pruning or fewer than three afterward.

An ordinary missing pair exclusive to a negative has a triangle link, so its quartet has a common fifth neighbor. In the absence of one, at most one exclusive pair there can be missing, consuming the exception. In particular if both negatives lack such a neighbor, only shared pairs and at most one other can be missing. The function **place** applies these bounds before and after choosing the missing pairs.

Let \(V\) be one of the negative quartets and \(z_V\) the count of missing pairs in it. By \(d(V)\ge-1\) the number of increments within it is at least
\[
 z_V-3+[V\text{ contains the flag}]+\sum_{T\subset V}l_T .
\]
The last sum is at least zero except that overlap three allows \(-1\) with two negatives and **requires at least one** for mixed signs. In the latter case the shared signed contribution starts at \(2-1\) and must be even.

### Additional costs of witnesses

In **supports** try marking the exceptional pair anywhere in the missing set or leaving it outside. Respect known uses of the exception. For the ordinary missing pairs exclusive to one negative \(V\), two sharing a vertex \(i\) have the same witness \(r\) outside \(V\). Their common triple has only one positive extension, seen in either triangle link. As in the [two-negative proof](double-negative/proof.md), all centers of degree at least two among these ordinary missing pairs share this witness. In the link at \(ir\) they force the triangle on \(V\setminus\{i\}\). If \(ir\) can be inside the other quartet we waive this charge. Otherwise an ordinary unit pair would have four or five edges, impossible after removing the triangle. This requires a distinct increment outside \(V\) or use of the exceptional pair. If the only witness is the flag, the triple with the missing pair has half-degree one there and forces at least one increment to the flag by \(d\ge-1\), also outside \(V\).

Compare these lower bounds with the available increments \(z-g\), allowing a free exception if still available. The two lists of charged pairs can coincide in at most one pair because each uses one common witness outside its own quartet. For the preliminary **banCount** test, use centers outside the opposite quartet and allow two lost centers for the possible removal of a marked missing pair. For mixed signs, if a missing double uses the exception and no increments remain, even one such center outside the double is impossible. We never require witnesses of disjoint links to agree without the preceding argument.

### Light vertices

Use the [local degree lemma](light.md) only for the mixed signs at members of \(P\setminus Q\). Any failure of the unmarked degree 12 requires incidence with the one exceptional pair or an increment. Degree below ten, or above thirteen with no missing pair there, requires an increment. If the exception is spent on a missing double, a degree failure away from that pair requires an increment as well. Count at most two endpoints per increment. A flag in this set needs an increment.

## Pair budgets

For each vertex \(i\) initialize a balance
\[
 R_i=12(1+k_i)-\deg_G(i)+2\deg_F(i).
\]
An incident edge owes \(2h_e+1+b_e\), where \(h_e=w_e-1+[e\in F]\) is its increment. The total owed is \(R_i\) by the vertex identity. Only a \(-2\) can refund one. With \(r\) unused exceptions no deficit exceeds \(r\), and the sum of deficits cannot exceed \(2r\). Before the crossing recursion charge these lower bounds on fees. Positive crossings without a double at core sizes three and four owe at least two and one respectively. At size three they must have \(b=1\), and at four a positive pair cannot use a \(-2\) position because that needs six edges. The missing double owes \(-1\). A shared missing pair of two negatives on three core vertices needs \(b=1\) and owes two. Reserve the forced exceptional slots, then replace each provisional fee by its actual value when visiting that crossing.

### Mixed support

A mixed quartet meets both \(A,B\). Each contains a crossing. For each crossing form the list of pairs among common neighbors that complete it to a clique. Visit the crossing with fewest undecided positions, treating earlier decisions as fixed. This assigns each mixed quartet just once, including quartets through the flag. Force each negative when encountered and always omit the double from this unsigned selection. Its signed contribution is added separately. Among undecided edges, putting a forest last speeds up parity checks. The XOR of chosen endpoint masks must end at zero. A bit absent from all future masks cannot be repaired, and each remaining edge changes only two bits.

For \(n\) chosen edges put \(L=n-2n_e+2p_e\). The four consecutive possibilities for \(b\) uniquely give \(w=\lfloor(L+1)/4\rfloor,\ b=4w-L\). Check the prescribed zero status, weight range, increment and exception budgets, and balances. For at most 17 free positions the program caches selections by their required parity vector. It permits up to 14 edges, the maximum \(4\cdot2+2+4\) for an unflagged crossing. Larger lists use direct recursion. Test the mixed triples supported on cliques and every two-by-two subset with the expansion for \(d\). A nonclique triple has half-degree zero. For internal weights start at one off \(F\), zero on \(F\), and allow the full remaining increment budget in each lower-bound test. Crossing weights and triple arrays are cleared when changing graphs.

### Completing the internal pair links

Here internal means within a side together with the flag if present. Include each negative quartet once in the fixed unsigned support even if internal. For an internal pair \(e\), let \(n\) count fixed incident quartets and \(p\) be the XOR of their other two labels. For every allowed coefficient and increment retain the necessary residual edge count
\[
 D_e=4w_e-b_e+2n_e-2p_e-n.
\]
All residual edges must lie in that side with the flag, avoiding both endpoints. Check the complete-graph capacity and that \(p\) is supported there with at most \(2D_e\) set bits. Empty boundary with a positive edge count needs at least three edges. Bound the remaining payment at each label by the sum of interval bounds and by the number of internal neighbors plus twice the remaining increments plus the remaining exceptions.

Fix a center \(z\). The remaining quartets through \(z\) yield a family of distinct positive triangles after deleting \(z\). On the other labels of its side, every degree is \(D_{zi}\) and each pair incidence parity equals its fixed parity from the quartets already selected. At the flag the two side families are separate. Enumerate the choices at incident pairs requiring the exact payment at \(z\), with total increments and exceptions no larger than the remaining budgets. For the flag, combine both side totals exactly. We relax other consistency requirements, including whether one would reuse any fixed exceptional position.

The function **feasible** decides these triangle conditions. The degree sum must be a multiple of three and dominate the number of odd pairs. Remove a vertex of minimum required degree \(d\). Its triangles give a simple graph of \(d\) edges on the others, with odd-degree set specified by the incident parity bits. The function **subgraph** tries all such graphs edge by edge. Subtract their degrees and toggle the associated pair bits, then recurse. The empty family works exactly at zero degrees and zero boundary. The cache keys contain all degrees and the complete parity mask.

### Common flag choices

In the mixed runs 54 supports pass all individual centers, all at \(k=1,(a,b,c)=(7,8,12)\). An individual test may spend the same exceptional position in incompatible ways at different centers. The function **joint** enforces a common choice on every flag pair.

For each vertex and again for the entire graph, propagate interval bounds on payments, increments and exceptional counts. The global payment is half the balance sum, the global remaining exceptional count is exact, and the increments have the common upper bound. For a crossing \(xy\) also require
\[
 \left|-1+w_{xy}+h_{ux}+h_{uy}-l_{uxy}\right|\le1,
\]
testing the two flag choices together with their budgets. Every value from an actual solution has support in these tests. Branch over every surviving choice on a nonsingleton flag pair, prioritizing those touching \(Q\). After at most fifteen steps all flag pairs are fixed. Repeat the center checks with these common choices. No branch survives in the stated ranges.

The log columns start with \(k,a,b,c,g\). The fields **mat**, **links**, **place**, **mix**, **triple**, **two**, **domains**, **core**, **flag**, **all** count successively retained graphs, placements and partial supports. The field **core** here means centers of the two quartets other than the flag. Zero fields are omitted. The program asserts that no final **pass** occurs.
