# At most four exceptional lag pairs with a doubled deviation

Use the [rank-30 restrictions](character-winding59.md) at 59.
For $s=1,\dots,29$ put $a_s=(M_s-19)/2$ and call $s$ exceptional
if $a_s\ne0$. Each nonzero entry is $\pm1$ or $\pm2$, at least
one is odd and their sum is zero.

**There are at least five exceptional sites by these tests.** The
[full test for a doubled deviation](character-double59.md) raises
the minimum to six.
For $Q=6$, exactly three sites must have 17 agreements and three
must have 21.

To see these consequences, if all exceptional entries have
magnitude one then their number is $Q$ and half are positive.
The tests at [two](character-winding59.md#the-fourteen-cases-at-q2)
and [four](character-four59.md) sites leave at least six.
Otherwise the tests below exclude every pattern on at most four
sites. At $Q=6$ an entry of magnitude two would leave only two
other nonzero entries, so that possibility is also excluded.

## Patterns with magnitude two

If there are at most four exceptional sites and at least one
entry of magnitude two, the only multisets of nonzero entries up
to sign are
\[
             (2,-1,-1),\qquad (2,-2,1,-1).
\]
Indeed the number of odd entries is positive and even. There must
be exactly two of them. With one more site they must have the same
sign, and with two more sites they must have opposite signs.

In the first case dilate the doubled site to 1 and take the
remaining unordered pair. This gives $\binom{28}2=378$ cases.
In the second case put $+2$ at 1 and $-2$ at $u$. Interchanging
rows and normalizing the positive doubled site again inverts $u$
in the group of order 29 of nonzero sites up to reversal.
Keep the smaller of $u,u^{-1}$ after reducing each up to sign.
The remaining $+1,-1$ can occupy any ordered pair of distinct sites
outside $\{1,u\}$. This gives $14\cdot27\cdot26=9,828$ cases.

## Tests

Use the [same norm argument](character-four59.md#replaying-each-exclusion)
with $A=\sum_{s=1}^{29}a_s(Z^s+Z^{-s})$. The spectral test allows
$\sum|a_s|$ units of rounding error at scale $2^{36}$ and certifies
strict comparisons in every case. Each surviving orbit requires
both signs to be possible for single rows. The [records](character-sparse59.json)
give the sites in the order of the multisets above, the excluded
sign, and either a divisor or the split factors with the counts
after each projection.

| Nonzero entries | Cases | Power bound | Coprime divisor | Split primes |
|---|---:|---:|---:|---:|
| 3 | 378 | 277 | 79 | 22 |
| 4 | 9,828 | 9,822 | 6 | 0 |

Run the [checker](character-sparse59.py) with Python 3.12 and
`python-flint==0.9.0`.

~~~sh
python3 -IB character-sparse59.py
~~~
