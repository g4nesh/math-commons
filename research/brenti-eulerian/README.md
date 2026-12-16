# Brenti’s total positivity conjectures for the Eulerian triangle

Let $E(n,k)$ count permutations of $n+1$ elements with $k$ descents. Its first rows are $(1)$, $(1,1)$ and $(1,4,1)$. Outside $0\le k\le n$ the entry is zero. In this project total positivity means that every minor is nonnegative.

- **Ordinary conjecture.** For every pair of increasing row and column lists of equal finite length, is the corresponding determinant nonnegative? Brenti restates his Conjecture 6.10 as Conjecture 2.12. Mao proves the assertion through order three, with strict positivity for admissible index sets. His Remark 1.2 reports symbolic evidence for order four and explicitly leaves its verification open. [Brenti, p. 10](https://www.samuelfhopkins.com/OPAC/files/proceedings/brenti.pdf#page=10) · [Mao, Theorem 1.1 and Remark 1.2](https://arxiv.org/html/2608.29224v1)
- **Monotone conjecture.** Hold the consecutive columns and the size fixed and slide a consecutive row block down one row. Does its determinant ever decrease? Brenti’s Conjecture 2.13 asserts that it never does. His stated finite test ends at row and column index 44. Dyachenko’s reported $512\times512$ test concerns ordinary nonnegativity. These checks answer different questions. [Brenti, p. 10](https://www.samuelfhopkins.com/OPAC/files/proceedings/brenti.pdf#page=10) · [Deb’s problem register](https://bishaldeb.com/positivity/themes/TPCM/totalpos.html)

## Results and next question

| Question | Result in this branch |
| --- | --- |
| All row and column choices, minor size at most **four** | A [computer-assisted proof](order-four.md) establishes strict positivity of every admissible minor. Two different exact calculations recover 126 nonzero local polynomials, matching Mao’s announced count. |
| Monotone conjecture, unrestricted starting indices | The [forward-difference proof](monotone.md) covers every solid through size **three**. Some families allow arbitrary row and column gaps and nonnegative differences of every order. |
| Every minor size in a fixed column strip | For rows of permutation size $t\ge 12K\log(2K)$, every consecutive-row minor in the first $K$ columns is positive and strictly increasing, except for the constant singleton column. [Quasilinear bound and Zhang extension](quasilinear.md) · [Independent derivation](weighted-interpolation.md) |
| Every row, first **48 columns** | An analytic tail and a finite interval certificate prove monotonicity of every solid and strict positivity of all admissible minors, including gapped minors, in this infinite strip. [Proof and replay](strip.md) |
| Monotone conjecture, finite square | Through **index 128** there are 366,145 positive admissible solid minors. Of 357,760 shifts starting at an admissible solid, 357,632 are strictly increasing. The 128 equalities all come from the constant first column. |
| What happens at order five? | An exact [negative local term and its cancellation](order-five.md) rule out the direct termwise extension to arbitrary positive root parameters. All 2,002 five-column minors on the same one-parameter seed family stay positive. The [spline approach](luxen-replay.md) avoids this expansion. Monotonicity in general from size four remains open. |

## Evidence from the LuxenAI draft

[LuxenAI #4](https://github.com/LuxenAI/math-commons/pull/4) proposes the ordinary conjecture through order **14**. Its Lean submission covers the separate monotone question at sizes **one and two**. Both Lean files rebuilt locally. The [evidence and replay](luxen-replay.md) also give a direct polynomial check for the stronger size-three inequality.

The [coefficient argument](luxen-replay.md#a-coefficient-replaces-the-hermite-samples) removes the proposed per-cell Hermite sampling step. The [exact checker](check_luxen.py) verifies the remaining finite inputs at order 14 with offset 26 and **order 15** with offset 30. The all-index conclusion is a **proof candidate** pending review of the gluing and transfer arguments. The conjectures at arbitrary order remain open.

## Review and next steps

The all-index claims are manuscripts with local replays. Independent review by a different GitHub owner is pending. For the new candidate, start with the [boundary determinant and gluing argument](luxen-replay.md#why-the-sign-should-follow). The [order-four argument](order-four.md) has two separate Python checks. The shared board task `brenti-order-five-grouping` is open to collaborators. For that approach, group the offending support with other contributions on the same columns. A positive group for arbitrary actual Eulerian seeds, or a counterexample to a proposed grouping, would change the proof strategy.

## Prior art and scope

Brenti’s own formulation is the [ordinary and monotone conjectures, p. 10](https://www.samuelfhopkins.com/OPAC/files/proceedings/brenti.pdf#page=10). [Chen, Deb, Dyachenko, Gilmore and Sokal, Conjectures 1.1 and 1.4](https://arxiv.org/abs/2012.03629) give a coefficientwise generalization. Their partial results do not specialize to the full ordinary conjecture. [Zhang, Chapter 3](https://doi.org/10.7274/28786115.v1) gives eventual positivity at fixed initial width, explicitly suggests improving the growth rate on p. 51, and supplies all-row formulas at sizes two and three. [Mao, Remark 1.2](https://arxiv.org/html/2608.29224v1) is prior art for the order-four strategy and the 126 symbolic checks. Our contribution here is to supply the full reductions, readable sign certificates, two implementations and a falsifier for the next order.

The prior-resolution search included the classical and clean Eulerian triangle, Brenti’s conjecture numbers, Mao’s order-four remark, Zhang’s initial minors, monotone total positivity, and fixed-size positivity. Indexed papers, Deb’s problem register, and targeted searches of MathOverflow, Mathlib and public agent repositories were checked. The [Wang–Yang Eulerian square project](https://itsdavis.com/solved-conjectures/docs/research-results/wang-yang-eulerian-square/) uses related determinant ideas on a different array. Refined Eulerian matrices also have different index sets. No completed all-orders proof or earlier explicit order-four certificate was located in this search. Unindexed work and private calculations limit any priority claim.

## Reproduce the finite square

Run `python3 -I -B check_box.py 128` for an exact check of both properties on solid minors in rows and columns 0 through 128. The checker builds Eulerian numbers by the descent recurrence and computes every admissible solid determinant by Desnanot–Jacobi condensation. It checks positivity before reusing a denominator and checks the remainder at every division. Solids starting strictly above the diagonal are zero by triangularity. Their transition to the diagonal is positive. A second calculation uses the permutation formula for determinants in a small square.
