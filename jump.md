# A local restriction on jumps

Use the hypotheses and monomial expansion in [the earlier proof](base/README.md). For any ordinary label \(i\) let \(M_i\) be its nonneighbors in the full interaction graph. A **jump** means \(|d(R\cup\{i\})-d(R)|=2\) for some set \(R\) not containing \(i\). Such a difference is independent of all the coordinates in \(M_i\). In particular one can take \(R\) disjoint from \(M_i\). On \(R\cup X\) as \(X\) varies over the subsets of \(M_i\), the two values before and after toggling \(i\) must be fixed at the two endpoints of the range. Consequently every quartic coefficient wholly in \(M_i\) vanishes. Indeed it is the highest-order coefficient of the corresponding constant restriction, unaffected by the fixed coordinates.

If \(M_i\) is nonempty, neither \(i\) nor any element of \(M_i\) is flagged. Since \(d(X\cup\{i\})=d(X)-1\), the polynomial \(q(X)=1-d(X)\) on \(M_i\) takes values zero and one. It is zero at the origin and one on each singleton. The jump would make \(q\) cubic or lower. If \(Q_j\) denotes its number of accepted sets on layer \(j\), then for \(n=|M_i|\)
\[
 Q_j=\sum_{h=1}^{\min(3,j)}v_h\binom{n-h}{j-h},
\]
with \(v_h\) the sum of coefficients of degree \(h\). Set \(v_1=n\), solve for \(v_2,v_3\) by trying all possible \(Q_2,Q_3\), and require every layer count to lie between zero and its size. This gives no possibilities at seven (restrict to seven for any larger set), only \((15,10)\) at six, and \((8,2),(9,4),(10,5),(10,6)\) at five. On nonneighbors \(q(jr)=2-w_{jr}\). Thus at six every pair has weight one, and at five at most two weights can differ from one. This argument uses no choice of quartet signs.

## Use on the cycle

The checker knows the interaction degree of each cycle vertex \(z\), since the two negative cliques and all cycle contacts are specified. For a nonadjacent row the two contacts to the cycle vertices at distance two are pairs inside \(M_z\). Count weights different from one on these pairs. For each \(z\) where the preceding bounds forbid a jump, check the difference across \(z\) on all inputs from the cycle and one or two rows. For example, on two selected rows with notation as in [the base calculation](base/double-negative/proof.md), put
\[
 h_z=x_z+y_z-1-M_z',\qquad b_i'=1-l_i-r_i+f_i
\]
where \(M_z'\) is the two-row half-degree. The possible differences are \(h_z\) plus any subset sum of \(b_z',b_{z+1}'\), since only the two adjacent cycle vertices enter. Take both extrema. On a single row replace \(h_z\) by \(x_z-1\) and \(b_i'\) by \(1-l_i\).
