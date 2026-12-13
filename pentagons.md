# Mixed signs on an induced pentagon

The [row generator](mixed/rows.py) and [finite-domain checker](mixed/pentagon.cpp) treat \(a_Q=-1,a_P=2\) under the [main assumptions](README.md). They cover either exceptional pair sign.

An induced pentagon \(C\) cannot contain a flag. Use indices modulo five, \(e_i=\{i-1,i\}\). A zero cycle weight would give three zero weights with the opposite vertex. A quartet support is a clique, so meets the pentagon in at most an edge. Thus \(d(C)=-4+\sum_{i}w_{e_i}\le1\) forces five unit weights. Put \(H_i=4-b_{e_i}\), and call a pair exceptional when \(b=1,-2\).

Minimize lexicographically the number \(s\) of exceptional cycle edges, then \(q=|Q\cap C|\), then the indicator that \(P\) meets the cycle in an edge. Arrange the \(Q\) vertices as \(0,\dots,q-1\). Write \(d=-1\) for a double meeting \(C\) at most once and otherwise let \(e_d\) be its cycle edge. Up to rotations and reflections, try

| \(q\) | \(d\) |
|---|---|
| 0 | \(-1,0\) |
| 1 | \(-1,0,2,3\) |
| 2 | \(-1,0,1,3\) |

The control tests all 121 placements before symmetry. Try \(H_i\in\{3,4,5,6\}\) with at most one 3 or 6. A doubled edge outside \(Q\) needs at least three residual edges, so \(H_d\ge5\) there. Use reflections \(i\mapsto q-1-i\) on vertices, hence \(i\mapsto q-i\) on columns, if the doubled edge is preserved. Use rotations also if both designated intersections are empty or ignored.

## Membership and row tests

A row mask \(m\) has low two bits \(q\) for a tracked exterior member of \(Q\), zero otherwise. If \(q>0\) track all \(4-q\) members. If \(q=0\) the negative never affects a cycle triple, and we relax exterior pair constraints accordingly. The upper part \(\lfloor m/4\rfloor\) is \(1+d\) at the two exterior double endpoints when \(d\ge0\). Try every coincidence with tracked negative members except equality of the two quartets. For \(d=-1\) a missing contact from \(P\) to \(i\) is marked by \(6+i\), using the sole exceptional pair outside the cycle. Allow any such contact, including on a negative member if the pair itself is outside \(Q\), and also allow none. Positive contacts from a singleton double need no mark.

For each exterior vertex \(j\), write \(k\) for its flag, \(x_i=w_{ij}\) and \(l_i=l_{e_i\cup\{j\}}\). Enumerate \(k=0,1\), \(k\le x_i\le k+2\), and forbid zeros at distance two. Test all \(S\subseteq C\) using
\[
 \left|-k+\sum_{i\in S}(x_i-1)+\sum_{e_i\subseteq S}(1-l_i)\right|\le1.
\]
The nonnegative \(l_i\) sum down their columns to \(H_i\). Let \(a,v\) indicate whether the row triple is in \(Q,P\) respectively. Then
\[
 0\le l_i+a-v\le\left\lfloor
 \frac{H_i+2[e_i\subset Q]-2[e_i\subset P]}{3}\right\rfloor.
\]
This is the degree bound in the simple even remainder. In particular \(l_i\le2\) except that a doubled endpoint on a cycle edge common to both quartets may have three. Noninteractions force zero. A missing double contact has only its prescribed double, and so contributes one on its doubled column if any and zero otherwise. For a missing negative contact the signed half-degree toward negative endpoints is zero and elsewhere at most one. At a singleton negative intersection at most one neighboring column can contribute, since a square's two exterior vertices are adjacent. At an edge intersection a nonzero value on the column going away from that edge requires a square. A triangle would make the two neighbors of the meeting vertex adjacent.

The cycle test at \(S=C\) gives \(L=\sum l_i\ge\sum x_i-1-k\ge2\), as two zero positions at distance two are forbidden. Thus \(22\le\sum H_i\le26\), and each row costs at most \(\sum H_i-20\). Among unmarked rows the cost-two possibilities are exactly the five types \(i\), of flag zero, unit weights at \(i-1,i,i+1\), unit entries in columns \(i,i+1\), and all other entries zero. This is checked while generating rows.

An exterior vertex may replace vertex \(i\) if it sees \(i\pm1\) and misses \(i\pm2\) in the full interaction graph. Whether it sees \(i\) is irrelevant. The two new contacts must include at least as many exceptions as the removed edges. Require one more if a nonmember of \(Q\) replaces a member. If \(q>0,d\ge0\) and this membership is unchanged, also require one more when a vertex outside \(P\) replaces an endpoint of \(e_d\). The number of required exceptions includes any forced positions outside the two new contacts. These include squares, missing doubles, and unit contacts outside \(Q\) carrying a half-degree of at least two on a triple outside \(P\). The latter need six edges, hence \(b=-2\). Take a maximum over replacements in each row, then sum across rows since the respective contacts are distinct.

### Why adjacent type counts are small

Apply this rule only to counted types whose zeros are genuine noninteractions and whose pair cannot occupy an exceptional quartet with a cycle edge. For two outside rows with data \(k,x,l\) and \(h,y,r\), denote their mutual weight by \(v\), the half-degrees with cycle vertices by \(M_i\), and the quartets on cycle edges by \(f_i\). Test all 32 inequalities
\[
 \left|v-1-k-h+\sum_{i\in S}(x_i+y_i-1-M_i)
 +\sum_{e_i\subseteq S}(1-l_i-r_i+f_i)\right|\le1.
\]
For types 0 and 1 the common zero at 3 forces \(v>0\). Only \(M_0,M_1,f_1\) can contribute. The evaluations at \(\{2,3,4\}\), adjoining 0 or 1, and at \(\{0,1,3\}\) give \(v,\ v+1-M_0,\ v+1-M_1,\ v-1-M_0-M_1+f_1\). Hence \(v=M_0=M_1=f_1=1\). This applies by rotation. If consecutive counts are positive both are at most two, since all cross pairs are forced in a link of degree two at each such row. Two and two saturate a square. A remaining one or two simple positive edges cannot be even. Exempt the column containing the negative edge from this last size test. A doubled column of size six would use the exceptional pair, so a type at either endpoint is impossible by replacement. A single leftover incidence at size five cannot be even.

## Filling columns

Enumerate the five type counts for undistinguished rows, each at most six by column sums. If \(r\) rows are distinguished and \(m'\) remaining untyped rows are unmarked, require \(m'\le\sum H_i-22\). The residual column target after type contributions is at least \(2[i=d]\), since the two double endpoints each contribute at least one, including an endpoint also in \(Q\). In the latter case the residual link must contain the negative edge, so its half-degree there is at least one before the negative correction. Its upper bound is
\[
 m'+r+2[i=d]+[H_i=6]+2[e_i\subset Q].
\]
Indeed a simple even graph of size at most six has at most one vertex of degree four and none of larger degree. At sizes seven and eight, there are at most two and three respectively of degree four by the degree sum and the need for at least five active vertices. Every double adds at most two to the half-degree sum. Group possible rows by cost, required exceptions, flag and five-vector, then fill the targets exactly by multisets, expanding all assignments within a group. Use at most one flag.

Apply [the light vertex test](light.md) at known cycle members of \(P\setminus Q\) when they have no increments. A degree other than 12 needs an incident exceptional pair. At a marked singleton with a missing double the degree must be at least 12. Set
\[
 B_i=2\sum_j x_{ji}-H_i-H_{i+1}=\sum_j(-b_{ij}).
\]
This is the incidence identity at cycle vertex \(i\). Each noninteraction has charge zero. Ordinary positive contacts have charge zero or one. Missing negative contacts need one or two and missing doubles need two. An exclusive unit double contact also requires one or two by the residual link bound. Use the resulting interval tests with \(1-s\) exceptional positions, charging a known missing double only once.

## Exterior pairs and consistency

Use the two-row inequalities above for \(k+h\le v\le k+h+2\). Triple half-degrees \(M_i\) are nonnegative. The general cap four follows from the unflagged pair in the triple, which has unsigned residual size at most \(10+2n_e-2p_e\). Its residual half-degree is at most the size divided by three. Restore one for a double through the triple and subtract one for a negative through it. A missing pair gives at most one, zero toward its negative endpoints. A unit pair gives at most two **unless it can lie in both quartets**, in which case allow three. The local example in [controls.py](controls.py) illustrates why.

Force \(f_i=-1,2\) at the prescribed positions and allow a binary value elsewhere. A positive ordinary entry needs both row incidences active after accounting for negatives. At zero mutual weight it also needs a possible common negative, since a missing double alone supports no ordinary entry. Impose \(f_i+f_{i+1}\le 2M_i+2[i,j,j'\in Q]\). The C++ pretest takes per-pair bounds on these variables before constructing full sum constraints.

Each cycle contact has a variable \(c_{ji}=-b_{ji}\) in \(\{-1,0,1,2\}\), fixed at zero for noninteractions and restricted at missing interactions as above. Enforce the charge sums \(B_i\), the off-cycle exception budget, the total weight bound and
\[
 \sum_{j'\ne j} f_{jj',i}=2l_{ji},\qquad
 \sum_{j'\ne j} M_{jj',i}=4x_{ji}+c_{ji}-l_{ji}-l_{j,i+1}.
\]
When membership data exclude both exceptional quartets at a unit pair, any half-degree above one requires \(-2\). The checker uses this at exterior pairs when \(q>0,d\ge0\) and at contacts when \(d\ge0\).

Fix a cycle vertex \(i\). For each triple of exterior labels use a variable for the positive quartet coefficient through \(i\). Omit the fixed negative position. Allow values up to two if the double could still meet \(C\) only once. Write \(\delta\) for the indicator that the corresponding total, pair or row is incident to the omitted negative quartet. The positive variables must sum respectively to
\[
 B_i+\delta,\qquad 2M_{jj',i}-f_{jj',i}-f_{jj',i+1}+\delta,\qquad
 4x_{ji}+c_{ji}-2l_{ji}-2l_{j,i+1}+\delta .
\]
These follow by subtracting the two adjacent cycle columns from signed incidence at \(i\), at the corresponding triple and at the corresponding pair. If no choice gives positive incidence on an exterior pair, no such positive triangle can contain that pair.

For each interval sum the checker removes a choice only when that choice plus bounds for the other terms misses the required interval. Repeat to stability. Then branch on undecided binary \(f_i\) values, choosing a column with fewest unresolved positions. Fixed signed and doubled values never branch. The depth limit is a relaxation, counting any unresolved node at the limit as a survivor. No survivor remains. The ten reference logs in [logs/](logs/) have names of the form **cQ_D.log**, with Q and D the numbers \(q,d\). The program asserts that no unresolved node remains for each run.
