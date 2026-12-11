# The six-lag reflection boundary at period 59

In a ternary Legendre pair of period 59, a component with exactly one unequal opposed pair about an ordinary reflection center must have **8, 10, 12, 14, 16 or 18 nonreal lags up to sign**. The other component can be arbitrary. The prior [one-split spectrum](one-split-spectrum.md) gave the range six to eighteen. The [arithmetic classification](one-split-six.md) removes 213 of the 251 six-lag first rows, and the complete physical search removes all 38 arithmetic residuals.

The mate's deficient color has 19 sites. Translate it to centroid zero and normalize the first row by the common dilation from the Fourier packet. Group the masks by the common second moment modulo 59, and identify a mask with its reversal. Conjugating the mate and reversing its sites preserves its autocorrelation and implements this mask reversal. The search visited all 20 split indices in both moment groups, with three first-moment slices for each index. The earlier [half-size bound](one-split-six-59-through15.md) covers splits 0–15. The present receipt includes all 120 cuts. The two groups include 44 first rows, six of them already eliminated arithmetically.

| Normalized second moment | First rows | Centered masks with the specified moments, up to reversal | First-prime row/mask records |
|---:|---:|---:|---:|
| 1 | 25 | 200,701,248,641 | 5,613 |
| 2 | 19 | 200,701,248,569 | 4,003 |

An [independent count over all 59 sites](one-split-six-59-mask-count.py) checks the size of both sets of masks without splitting into positive and negative halves. Multiply
\(\prod_{j=0}^{58}(1+t x^j y^{j^2})\) modulo \(x^{59}-1,y^{59}-1\). The coefficient of \(t^{19}x^0y^v\) counts all centered size-19 supports of second moment \(v\). A reflection-fixed support has zero and nine complete opposite pairs. The coefficient of \(t^9y^v\) in \(\prod_{j=1}^{29}(1+t y^{2j^2})\) counts them. At moments 1 and 2, respectively, the centered counts are 401,402,327,534 and 401,402,327,394, with 169,748 and 169,744 fixed by reflection. Half the sum of the centered and fixed counts gives the corresponding orbit total in the table.

Across both groups, 9,616 first-row/mask records passed the discriminants at 709. Every one failed the check at 827. The [raw receipt](one-split-six-physical59.json.gz) includes the packets' defining rows and every emitted cut. Its [summary](one-split-six-physical59.json) records coverage of the arithmetic residuals. The receipt replay checks the input, independently counts the half-subset joins, reconstructs the two-prime tests on the emitted masks and requires all arithmetic residuals to be covered. The original enumeration supplies completeness of the first-prime survivor list.

~~~sh
python3 -IB one-split-six-59-mask-count.py
python3 -IB fixed-row-evidence.py replay one-split-six-physical59.json.gz --complete
~~~
