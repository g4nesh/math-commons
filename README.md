# Two exceptional quartets and one exceptional pair at excess six

**Private, computer-assisted candidate proof.** Let \(Q\) have coefficient \(-1\). Let \(P\ne Q\) have coefficient \(+2\) or \(-1\). Allow either \(+1\) or \(-2\) at one arbitrary pair. Under the assumptions below, the two cases with \(a_P=2\) are excluded. There is a partial reduction for each sign when \(a_P=-1\). All four cases allow all overlaps, all locations of the exceptional pair, and either no flag or one flag.

Let \(G\) be the full interaction graph, \(k\) its flag count, \(\delta=|E(G)|-70-4k\) and \(t_*=|Q\cap P|\). Call a pair in \(G\) of weight zero **missing**. In the table, an open range only means it has not been ruled out here.

| Signs at \(Q,P\) | Nonbipartite complement | Bipartite complement |
|---|---|---|
| \(-1,2\) | [Excluded](pentagons.md) | [Excluded](bipartite.md) |
| \(-1,-1\) | [Nine pentagon classes and all longer shortest odd cycles excluded](double-negative/proof.md). Further restrictions below. | [Still open](bipartite.md) for \(3\le\delta\le6\) without a flag, and \(2\le\delta\le6\) with a flag. At \(k=1,\delta=2\) only \(t_*\le2\) remains. |

**In all four cases a triangle of missing weights is excluded.** With two negatives the only possible location is a shared triple with signed half-degree \(-1\). Local parity and the triple inequality allow it. None of our initial tests discards it just for being a triangle.

## Additional reductions for two negatives

Use [the base calculation](double-negative/proof.md) including its particular minimizing choice of induced pentagon. Each negative meets that pentagon once. The three remaining placements are modes 3, 4 and 6. We extend the same checker with one further argument giving the total overlap. The number of labels of membership mask 3 in the pentagon and the eleven exterior rows together must equal that argument.

* For different meeting vertices (modes 4 and 6), both overlap two and overlap three are impossible. The tests use all mutual weights and retain all compatible shared triples. See [overlap two](logs/d2.log) and [overlap three](logs/d3.log). Only overlap zero or one remains.
* For the same vertex (mode 3), test overlap three **with all three weights of the shared triple zero**. The two exterior rows with mask 3 must have zero contact to the common vertex and zero mutual weight. At each other cycle vertex at most one weight to this triple can vanish, since a second zero triangle would lie outside the shared triple. These are the only extra restrictions used by the [mode 3 calculation](logs/single.log). Overlaps one to three without that zero triangle remain open.

The [crossing argument](bipartite.md) tests the shared triangle separately beyond the general two-negative ranges. We do not infer \(l_T\ge0\) in the remaining two-negative cases merely from absence of a zero triangle. We have not settled excess six, the three-quartet cases or the Boolean sensitivity problem.

## Normalization and dependencies

Let \(g(y,x)\) be Boolean with \(y\) of weight two and sixteen ordinary bits of weight one. Require weighted real multilinear degree at most six, value zero at the origin, one at each singleton, and invariance under simultaneous complementation of all ordinary bits. Put \(d(x)=g(1,x)-g(0,x)\), \(D=16d\). The uniform Walsh expansion of \(D\) has levels zero, two and four by weighted degree and symmetry. Its coefficients are integral by integer monomial inversion and the Walsh substitution. Write \(t=D_0\) and \(D_j\) for level sums, with pair and quartet coefficients \(b_e,a_X\).

Here are the imported results and the exact scope of reuse.

* The [profile argument](sources/bipartite/evidence/quadratic/pivot/README.md) gives \(k_i=-d(\{i\})\in\{0,1\}\), \(k=\sum k_i\le1\), and its initial scalar profiles give \(-2\le t\le6\) for \(k=0\), \(0\le t\le5\) for \(k=1\). In particular \(D_2=-32-4k-2t<0\) and \(D_4=48+4k+t>0\). These are general restrictions on this normalization.
* The [extension result](sources/bipartite/evidence/quadratic/extension/README.md) gives five-vertex-connectivity of the full interaction graph of \(d\). Its edges are pairs occurring together in some nonzero monomial of \(d\). This definition includes interactions of zero quadratic weight. Only the graph on all sixteen labels is assumed five-connected.
* The [clean note](sources/bipartite/evidence/quadratic/clean/README.md) records useful identities and a component argument. We use the identities before specializing the signs. The sign-specific arguments below explain where these apply.
* The [nine-block result](sources/nine-block/DEGREE.md) gives minimum degree six, at least seven if flagged. At degree six the nine nonneighbors are a clique, every incident weight is positive and there is no flag. If two neighbors \(j,r\) of such a vertex \(i\) were nonadjacent, \(d(jr)=-1\) and \(d(ijr)=-2+w_{ij}+w_{ir}\ge0\). This contradicts the nine-input restriction there with \(T=\{j,r\},X=\{i\}\). Thus the closed neighborhood is a clique too. In particular every nonbipartite complement requires minimum interaction degree seven. The separate two-plus-nine analysis is unnecessary.

With \(e,T,X\) respectively pairs, triples and quartets and \(S\) a set of ordinary labels, expansion of the Walsh characters gives
\[
\begin{aligned}
 d(S)&=1-\sum_{i\in S}(1+k_i)+\sum_{e\subseteq S}w_e
     -\sum_{T\subseteq S}l_T+\sum_{X\subseteq S}a_X\in\{-1,0,1\},\\
 l_T&=\tfrac12\sum_{X\supset T}a_X\in\mathbb Z,\qquad
 w_{ij}=1+k_i+k_j+d(\{i,j\}),\\
 \sum_{T\supset e}l_T&=\sum_{X\supset e}a_X=4w_e-b_e,\qquad
 \sum_e w_e=(D_2+6D_4)/4=64+5k+t\le70+4k,\\
 \sum_{e\ni i}(2w_e+b_e)&=12(1+k_i),\qquad
 \sum_{X\ni i}a_X=2\sum_{e\ni i}w_e-4(1+k_i).
\end{aligned}
\]
Indeed the sum of pair and quartet coefficients containing \(i\) is \(8(1+k_i)\) by its linear monomial. Summing the pair identity at \(i\) counts each quartet there three times, yielding the last two equations. A flag \(u\) with \(k_u=1\) is universal.

All coefficients other than the listed exceptions are ordinary, with \(a_X\in\{0,1\}\) and \(b_e\in\{0,-1\}\). Parseval gives the excess
\[
 \mathbb E D^2-t^2-|D_2|-|D_4|
 =\sum_e b_e(b_e+1)+\sum_X a_X(a_X-1).
\]
Each listed exceptional entry costs two and there are three such entries in each case.

## Links and the mixed signs

An interaction comes from a positive weight or from a nonzero quartet, since every nonzero triple lies in a supporting quartet. At each pair \(e\), consider the edges \(X\setminus e\) of the quartets through it. Drop the double position if present and count negative positions once as unsigned edges. The resulting simple graph is even at every vertex by integrality of \(l_T\). Write \(n_e\) for the number of negative positions through \(e\), and \(p_e\) for the double indicator. Its size is
\[
 4w_e-b_e+2n_e-2p_e .
\]
Degree \(2j\) needs at least \(3j\) edges by summing degrees at the vertex and its neighbors. Any active simple even link needs at least three edges.

With mixed signs \(l_T\ge0\) by parity and the single negative, so no three pair weights on a triple vanish. A zero weight outside the quartets gives an empty link and \(b=0\). A zero weight in both is impossible, since there is a mandatory negative and size at most two. In \(P\) alone a zero weight needs the sole \(-2\) coefficient and only the double in its link. In \(Q\) alone its link is a triangle at \(b=-1\) and a square at \(b=-2\). Its signed half-degree at either negative endpoint is zero.

Write \(F\) for the missing interactions, \(z=|F|\) and \(I=\sum_e\max(0,w_e-1)\). Always \(\delta\le z-I\). In the mixed case at most four missing pairs lie in \(Q\), by triangle-freeness. If four lie there, \(d(Q)\ge-1\) requires an increment in \(Q\). Thus even allowing a fifth in \(P\), \(\delta\le4\).

For mixed signs it follows that \(G\) has at most \(74+4k\) edges. After deleting the universal flag if present, the complement on \(n=16-k\) labels is triangle-free with at least 46 or 42 edges respectively. A shortest odd cycle is induced. Each exterior vertex meets it at most twice, since three or more neighbors imply an odd gap of at most the cycle length minus four and hence a shorter odd cycle. For an odd cycle of length \(r\ge7\), Mantel's bound on the remaining labels gives
\[
 r+2(n-r)+\lfloor(n-r)^2/4\rfloor
 \le 45\ (k=0),\quad \le39\ (k=1).
\]
Therefore either the complement is bipartite or it has an induced pentagon, also a pentagon in \(G\).

For two negatives the analogous bound is \(\delta\le6\). The [separate seven-cycle argument](double-negative/proof.md) covers the resulting extra possibilities.

## What the logs count

Across the ten mixed pentagon placements, 491,452 charged profiles reached the exterior pair test. Of these, 287,623 had nonempty pair domains. None survived the sum and triangle checks with branching. Across the mixed crossing ranges, 996,374 matrices passed the matching check. Exactly 54 partial supports passed the individual vertex tests, all in the flagged \(7+8\) split with 12 crossings. None survived the common flag choices. These are counts of the enumerated records. Equivalent graphs can occur more than once.

## Review scope

The files under **sources/** are excerpts from two private revisions. The imported profile, connectivity, clean and nine-block notes are from **a227d833d98dc2e89b0a93983cc605c9dab64626**. The [input manifest](double-negative/SOURCE) records their hashes. The older [local component calculation](sources/proof.md) and [degree-domain code](sources/bipartite.py) are from **c52beabef871d4501aa5dea0015e7215ef6dc959**, positive one-quartet case. We rederive the needed local statement in [light.md](light.md) and call only its component routines. We do not rely on its sign exclusions. Relative links within the older notes can refer to files in those private repositories. The present replay checks the new deductions, with the stated upstream lemmas taken as inputs.

The base two-negative verification was developed separately. The added restricted runs use a common implementation with it, so agreement between those runs would not be an independent proof. [Local controls](controls.py) test both exceptional pair signs on explicit partial links, failed parity after damaging the support, an isolated double, a unit link with signed half-degree three, the pair inversion and the placement symmetries. They are local examples only. The [triangle controls](controls.cpp) compare the recursive solver with brute force on five labels and test a 14-edge parity selection. Larger uncompleted runs are excluded from the claims and logs. This is a finite integer verification for review, without a proof assistant.

## Reproduction

Use Python 3.11 or newer with assertions, Bash, g++ with C++17, GNU diff and sha256sum. The verification needs no network or external data. From the extracted archive, verify the manifest and run each stage in sequence. Each stage compares its output to its reference log and fails on a difference. On a machine with a time or usage guard, run the individual stages separately under that guard.

~~~sh
sha256sum --quiet -c SHA256SUMS
for stage in controls checks main mode8 d2 d3 single \
             c-small c-minus c-three m0 m1 m13 m14 n0 n1 overlap t0 t1
do
    bash replay.sh "$stage" || exit 1
done
~~~

Stages **checks**, **main** and **mode8** cover the two-negative base calculation. The next three add the singleton restrictions above. The **c** stages check the ten mixed pentagon classes. The last nine test the [crossing ranges](bipartite.md). The ZIP also contains the revision in **COMMIT** and a Git bundle of that isolated commit.
