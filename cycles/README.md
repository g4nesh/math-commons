# Last three pentagon subcases for two negative quartets

This is a conditional computer-assisted exclusion, for review. Assume the normalized gate and imported graph results of **c486a28738b2e928b8b4e9cbab3e9504433189e6**, followed by the cycle minimization and jump restrictions in **83f067a23e6245b4833c94649e9580eda1cd8204**. Allow one exceptional pair of either sign. The earlier deductions leave one selected induced pentagon with the two negative quartets meeting it in singletons. The new checks cover exactly the following modes and overlaps.

| Run | Singleton meetings | Total quartet overlap | Row tables | Survived earlier tests | Survived the cut |
|---|---|---:|---:|---:|---:|
| [31](31.log) | same vertex | 1 | 571291 | 0 | 0 |
| [32](32.log) | same vertex | 2 | 811711 | 2 | 0 |
| [41](41.log) | adjacent vertices | 1 | 309102 | 0 | 0 |

The [row generator](rows.py) is unchanged from 83f067a. The [checker](pentagon.cpp) has a new final necessary test **cut_obstruction** after the original branching test. It rejects no earlier row. It tests the whole row table regardless of the last partial assignment of exterior pairs. Equivalent tables can be counted more than once. In fact the two residual tables differ by interchanging the negatives.

## The cut

Use indices modulo five. The two residual tables have the same cycle column sizes \((5,5,4,5,5)\). All labels are unflagged. Both negatives contain cycle vertex 0 and no other cycle vertex. The exterior weights in order \(0,1,2,3,4\) are as follows.

| Group | Multiplicity | Weights |
|---|---:|---|
| \(W\) | 5 | 10011 |
| \(U\) | 3 | 01110 |
| \(U\) | 1 | 11100 |
| \(U\) | 2 | 11110 |

No member of \(W\) lies in either negative. A zero-weight pair can interact only if it lies in a negative, by the even link bound. Thus there are no interactions from \(W\) to 1 or 2, or from \(U\) to 4. Inside either group every pair has positive weight, since they have a common zero contact and three zero weights on a triple were excluded in c486a28. This is precisely where we use that earlier exclusion, which allowed signed half-degree \(-1\) during its proof.

Delete labels 0 and 3. The two sides are \(W\cup\{4\}\) and \(U\cup\{1,2\}\). All crossings are between \(W\) and \(U\). They have positive weight since they lie outside both negatives. Call their number \(c\). The cycle, cycle contacts and within-group pairs spend at least
\[
 5+35+\binom52+\binom62=65
\]
units of the unflagged bound 70. Hence \(c\le5\).

Five-connectivity of the original interaction graph forces a crossing matching of size three. Otherwise König's theorem supplies at most two further labels covering every crossing, disconnecting the two sides while 4 and 1 survive. At crossing degrees \(x,y\), the crossing has at most \(x+y-2\) common neighbors in the two sides and at most two more among the deleted vertices. Its link is a nonempty simple even graph, with \(4w-b\) edges. It needs at least four vertices except that the sole \(+1\) pair can use three. Indeed on three labels only a triangle is possible. Summing on the matching gives \(2c\ge 4+4+3=11\), contradicting the upper bound. For \(-2\) the bound strengthens to twelve. This proves the exclusion in both signs.

## Replay and controls

Run **bash replay.sh 31**, **bash replay.sh 32**, **bash replay.sh 41** and **bash replay.sh controls** here. Each stage compares exact output with an included log. Use Python 3.11 or later and GNU C++17 with assertions. [Controls](controls.py) reconstruct the actual masks and weights from each residual row ID, verify the budget independently and try all 379 matrices after fixing a diagonal three-matching and adding at most two edges. Adding three edges in a six-cycle passes the degree bound, a check against overstatement. The controls also enumerate the small even links.

Together with the two stated inputs this excludes the nonbipartite complement branch for these signs. No other graph branch or global claim follows from this calculation alone.
