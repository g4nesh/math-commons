"""Exact checks of the LuxenAI Eulerian claims. See luxen-replay.md."""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations_with_replacement, permutations, product
from math import comb

if not __debug__:
    raise RuntimeError("Run without -O so that all assertions are checked")


@lru_cache(None)
def piece(q, a, weighted):
    # q! M_(q+1)(a+u) or (q-1)! (a+u) M_q(a+u).
    order = q if weighted else q + 1
    d = order - 1
    p = [sum((-1)**j * comb(order, j) * comb(d, i) * (a-j)**(d-i)
             for j in range(min(a, order)+1)) for i in range(d+1)]
    if weighted:
        p = [a*v + w for v, w in zip(p+[0], [0]+p)]
    return p + [0]*(6-len(p))


def kernel(cell):
    # Expand both determinants by columns, then parametrize ordered points.
    poly = defaultdict(int)
    for rows in permutations(range(3)):
        sign = (-1)**sum(rows[i] > rows[j] for i in range(3) for j in range(i+1, 3))
        for weighted, factor in ((False, 6), (True, -1)):
            cols = [piece(3+r, a, weighted) for r, a in zip(rows, cell)]
            for i, j, k in product(range(6), repeat=3):
                coef = sign * factor * cols[0][i] * cols[1][j] * cols[2][k]
                if coef:
                    # u_i is the product of x_i,...,x_last over its equal-knot group.
                    if cell[0] == cell[1]:
                        j += i
                    if cell[1] == cell[2]:
                        k += j
                    poly[i, j, k] += coef
    return {e: v for e, v in poly.items() if v}


def check_kernel():
    # Substitute x = y/(1+y) in each variable and clear positive denominators.
    zeros = []
    for cell in combinations_with_replacement(range(6), 3):
        poly = kernel(cell)
        if not poly:
            zeros.append(cell)
            continue
        for axis in range(3):
            degree = max(e[axis] for e in poly)
            out = defaultdict(int)
            for e, value in poly.items():
                gap = degree - e[axis]
                for i in range(gap+1):
                    key = e[:axis] + (e[axis]+i,) + e[axis+1:]
                    out[key] += value * comb(gap, i)
            poly = out
        assert min(poly.values()) >= 0 and max(poly.values()) > 0, cell
    assert set(zeros) == {(a, 5, 5) for a in range(6)} | {(4, 4, 4), (4, 4, 5)}
    print("Ordered cells: 8 zero, 48 nonnegative without subdivision")


@lru_cache(None)
def eulerian(n, k):
    if k < 0 or k > n:
        return 0
    return sum((-1)**j * comb(n+2, j) * (k+1-j)**(n+1) for j in range(k+1))


@lru_cache(None)
def solid(m, n, k):
    if not m:
        return 1
    if m == 1:
        return eulerian(n, k)
    if k > n:
        return 0
    cross = solid(m-1, n, k) * solid(m-1, n+1, k+1)
    cross -= solid(m-1, n+1, k) * solid(m-1, n, k+1)
    divisor = solid(m-2, n+1, k+1)
    assert divisor > 0
    value, rem = divmod(cross, divisor)
    assert rem == 0
    return value


def check_start(r, theta):
    count = 0
    for m in range(1, r+1):
        for n in range(theta-1):
            for k in range(n+1):
                assert solid(m, n, k) > 0, (m, n, k)
                count += 1
    assert count == r*theta*(theta-1)//2
    print("Positive initial solids:", r, theta, count)


def check_chain(r, theta):
    """Verify every prefix Wronskian of the chain, using the Wronskian identity."""
    from flint import fmpz_poly as Poly

    assert theta >= r + 1
    x = Poly([0, 1])
    last = theta + r - 1
    widths = set()
    pieces = 0
    for j in range(last - 1):
        # Wronskians of length 0 and 1, then consecutive families of length k.
        lo = max(theta, j + 1)
        prev = {b: Poly([1]) for b in range(lo, last + 1)}
        row = {}
        for b in range(lo, last + 1):
            row[b] = sum((-1)**i * comb(b, i) * (x + j - i)**(b-1)
                         for i in range(j+1))
        for k in range(1, last-lo+2):
            following = {}
            for b, p in row.items():
                if b < last:
                    assert p.degree() == k*(b-1)
                    # y^d p(1/y) at y = 1+z. Covers the open unit interval.
                    q = Poly(p.coeffs()[::-1])(1+x)
                    assert q and min(q.coeffs()) >= 0, (r, b, k, j)
                    assert (j == 0 or p[0] > 0) and (j == b-1 or p(1) > 0)
                    pieces += 1
                    widths.add((b, k))
                if b+1 in row:
                    right = row[b+1]
                    numerator = p*right.derivative() - p.derivative()*right
                    following[b], rem = divmod(numerator, prev[b+1])
                    assert not rem
            prev, row = row, following
    assert len(widths) == r*(r+1)//2 - 1
    assert pieces == sum(b for b, _ in widths)
    print("Order, offset, Wronskians, pieces:", r, theta, len(widths), pieces)


if __name__ == "__main__":
    import sys
    assert sys.argv[1:] in ([], ["--chain"])
    check_kernel()
    assert [[solid(3, n, c) for c in range(n+1)] for n in range(3)] == [
        [1], [23, 1], [235, 620, 1]]
    for n in range(31):
        for c in range(n+3):
            assert solid(3, n+1, c) >= comb(c+3, 3) * solid(3, n, c)
    for order, offset in ((14, 26), (15, 30)):
        check_start(order, offset)
        if "--chain" in sys.argv:
            check_chain(order, offset)
