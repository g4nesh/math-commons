# A winding bound from five consecutive increments

For cyclic ternary Legendre pairs of length $n=3h-1$, write $D(t)$ for the first row's signed winding at stride $t$. If $t,2t,\ldots,5t$ are nonzero modulo $n$, then
$$
 |4D(t)+D(2t)|\le 2h,\qquad |17D(t)-10D(2t)|\le 11h-2,
 \qquad \boxed{|D(t)|\le \lfloor(31h-2)/57\rfloor}.
$$
In particular **every nonzero lag has absolute winding at most 9 at period 53 and at most 10 at period 59**. If the bound is met, orient the first row to have positive winding there. The winding at twice the lag then lies in $\{-4,-3,-2,-1,0\}$. If it is zero, each row has exactly $h-1$ agreements at twice the lag. These are necessary conditions. No assumption is made on shared colors, other lag windings or the symmetry of the rows.

## An elementary bound from three increments

Represent differences modulo three by $0,1,-1$. At each nonzero stride their combined counts are $(2h-2,2h,2h)$ by the defining equations. The signed sum in one row is divisible by three by cyclic cancellation. Its quotient by three is that row's winding. The two windings are opposite.

Assume first only $t,2t,3t$ are nonzero. Negate the second row and optionally both rows. Let $d,e$ be the resulting common windings at $t,2t$. Work on the cycles of stride $t$ in both rows. An increment is the difference across one step on these cycles. Among both rows let $m$ count negative increments, so $m=2h-3d$ and there are $4h-m$ positive increments. Write $Z=2h-2$.

Count adjacent increment pairs across both rows. Let $r$ count exits from zero, $p$ entries to plus, $u$ adjacencies of zero and minus in either order, and $v$ pairs of successive minuses. The agreements at $2t$ come from the $Z-r$ pairs of zeros and all adjacent opposite signs. Hence the latter number is $r$. Counting the boundaries incident to each sign gives
$$
 2m=r+u+2v,\qquad 2p=r+(2r-u).
$$
The first equality counts each minus twice. The second counts plus boundaries with a minus and with a zero. A double plus contributes $-1$ to the signed sum at $2t$ instead of $2$, and a double minus gives the reverse correction. Thus
$$
 6e=12d-3(4h-m-p-v),\qquad e=2h-4d-u-v.
$$

A triple of increments sums to zero modulo three precisely if all three are equal or all three distinct. Let $H$ be the sum of the following counts.

* Zeros with both neighbors nonzero, and pluses with neither neighbor a plus.
* Triples of minuses, and triples with all increments distinct.

The number of triples of zeros is $Z-2r$ plus the first correction for isolated zeros, by inclusion-exclusion on the two boundaries at a center. Similarly the number of triples of pluses is $4h-m-2p$ plus the correction for isolated pluses. The agreement count at $3t$ is therefore $Z=Z-2r+4h-m-2p+H$, or
$$
 0\le H=11m-4h-6u-10v=6h-9d+6e-4v.
$$
This gives $3d-2e\le2h$, while $4d+e\le2h$ follows from $u+v\ge0$. Both signs are allowed. Combining gives $11|d|\le6h$, already enough for the two absolute bounds at 53 and 59. The count applies unchanged to constant cycles.

## An integer certificate for the stronger inequality

Now also require $4t,5t\ne0$. For each block $b$ of five increments put $s_j$ equal to the signed representative of the sum of its first $j$ entries and $C_j=[s_j=0]$. Define
$$
 g(b)=30-30C_1-18C_2+24C_3-3C_4+3C_5-34s_1+20s_2.
$$
Let $a,c$ be the four-entry prefix and suffix of $b$. The following finite calculation verifies $g(b)+V(a)-V(c)\ge0$ for all 243 blocks. It specifies the potential completely.

1. Initialize $V$ to zero on all 81 four-entry strings.
2. Repeat 80 times, replacing each $V(c)$ simultaneously by the minimum of itself and all $V(a)+g(b)$ over blocks ending in $c$.
3. The minimum of $g(b)+V(a)-V(c)$ over all blocks is zero.

The [integer replay](increment-winding.py) stops the iteration early if the values stabilize. The final 243 comparisons certify nonnegativity. Summing the inequalities on both cyclic streams cancels the potential and uses $\sum C_j=Z$ for each $j$. Thus
$$
 6(34d-20e)\le30(2n)-24Z=132h-12.
$$
This gives $17d-10e\le11h-1$. Equality would require every block to have zero slack.

Treat each zero-slack block as a directed edge from its prefix to its suffix. Only edges with a return path can occur on a cyclic stream of zero slack. The same replay computes reachability on the 81 vertices. The surviving edges containing a minus, written as five-character strings, are exactly

~~~
-++-+   ++-++   +-++-
-00++   0-00+   00-00   +00-0   ++00-
~~~

The first line forms an isolated directed cycle of length three. All its vertices contain a minus, so the displayed list suffices to check isolation. It cannot occur since each stride cycle has length dividing $3h-1$. The second line gives a zero on either side of each minus (look at the block centered on it). There are then no opposite adjacent signs. Thus $r=0$, so no zero has a nonzero neighbor. This excludes all minuses, contradicting $11m\ge4h$.

Consequently $17d-10e\le11h-2$ by integrality. Adding ten times $4d+e\le2h$ and using both orientations proves the boxed bound.

## At the limits for 53 and 59

Here $d=h/2$ after orientation. Substitution gives $-(5h/2-2)/10\le e\le0$, yielding the stated five integer candidates. For one oriented row let $u_i,v_i$ be its contributions to $u,v$. The row has $2d-e+v_i$ double pluses by the same signed-sum correction. A negative step at $2t$ comes from a double plus or a zero next to a minus. Using the signed sum $3e$ in that row, its number of agreements is
$$
 M_i(2t)=n-4d-e-2(u_i+v_i)=h-1-e-2(u_i+v_i).
$$
Since $u+v=-e$, this lies between $h-1+e$ and $h-1-e$ in steps of two. For $e=0$ both rows have $M_i(2t)=h-1$ and every minus increment has plus neighbors on both sides. This applies in particular to the magnitude-ten [single nonreal lag](skew-lags.md) case at 59.

Run `python3 -IB increment-winding.py` for the local checks and two dual certificates, including a deliberately lowered constant in each. The controls include pairs at lengths 5 and 8 from [the color-run check](run-bound.py) and the [period-11 example](skew-lags.md) under every independent rotation, stride and sign choice. Changing the first digit of the first length-11 row from zero to one fails at stride one with counts $(7,6,9)$.
