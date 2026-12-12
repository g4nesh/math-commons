# Excluding the subgroup of order 177 at weight 19

For a period-59 primitive-zero alignment with 19 changes and equal
deficits, the [binary lift](asymmetric59-rank19.md) has a norm-one
parameter $v=(T_0+\mu)/(\mu+A_0)$. For each of the 40 asymmetric
classes, **the order of $v$ in a physical pair must be divisible by
3,033,169**. The group has order $2^{29}+1=177\cdot3{,}033{,}169$,
and its last factor is prime by the trial divisions in the
[field constructor](asymmetric59-lift.py). It suffices to exclude
$v^{177}=1$. The result leaves the other phases undecided.

## Count by exact order

The [replay](asymmetric59-torsion19.py) uses all 14,736 orientations
with the first change positive in every class, and all three common
deficient letters. There is no arithmetic filtering. Each test fixes
a class, signs, deficit and phase. The consistency column counts tests,
and subsequent columns count fillings including kernel choices.

| Order | Tests | Consistent | All digits nonzero | Balanced | Exact pairs |
|---:|---:|---:|---:|---:|---:|
| 1 | 1,768,320 | 25,821 | 1 | 1 | 0 |
| 3 | 3,536,640 | 0 | 0 | 0 | 0 |
| 59 | 102,562,560 | 373,274 | 4 | 0 | 0 |
| 177 | 205,125,120 | 744,935 | 9 | 0 | 0 |

The only balanced filling is on class 8 in increasing mask-pair order,
with negative bitmap 481076 (least significant bit first on the sorted
support), deficient letter $\omega$ and $v=1$. Both rows vanish at the
first primitive factor. The lag-one counts of exponent differences
$0,1,2$ are $46,36,36$, failing the required $38,40,40$.

## Linearization across orientations

The subgroup consists of the 177 distinct $\omega^k z^j$.
For a fixed phase $v$ and deficient letter $d$, the right side of the
linear lifting system $(C,B,P)$ is
\[
  ( (1+v)\mu,0,d )+
  \sum_{i\text{ negative}}
       (v m_i z^i, B(m_i Z^i),0).
\]
Here $Z$ denotes the polynomial variable. Reducing the constant and
each summand separately gives a particular filling and a residual,
each affine in the sign bits. One bit per orientation in a Python
integer allows simultaneous evaluation. A test is consistent exactly
when all residual bits vanish. For each kernel choice require that
at every site the two bits of its letter do not vanish together.
The same kernel choice must work at all sites.

For the first and last sign bitmap of each class, all three deficits
and all 177 phases, the replay also uses the original packet in its
phase generator basis. Both consistency and the existence of a
nonzero filling must agree with the simultaneous evaluation. The 14
nonzero fillings are reconstructed and checked against both field
equations and the principal value. Every balanced survivor is tested
on all 58 integer lags.

Run with standard Python from the extension directory.

~~~sh
python3 -IB asymmetric59-rank19.py
python3 -IB asymmetric59-torsion19.py
~~~
