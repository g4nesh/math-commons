"""Binary consistency for equal deficits and 19 primitive-zero changes at 59."""
from argparse import ArgumentParser
from collections import Counter
from functools import reduce
from itertools import combinations, product
from math import isqrt
from operator import xor
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
LOW = (1 << 58) - 1


def need(ok, reason):
    if not ok:
        raise ValueError(reason)


def inputs(folder):
    ext = runpy.run_path(str(folder / "primitive-zero-extended19.py"))
    lift = runpy.run_path(str(folder / "asymmetric59-lift.py"))
    masks = sorted(k for k, v in ext["recover"]().items() if v == (19, 10266))
    need(len(masks) == 40, "asymmetric class count")
    return masks, ext["AUDIT"], lift


def orientations(colors):
    # Directly count both changed rows over all signs, first sign positive.
    bits = [sum(1 << j for j, c in enumerate(colors) if c == i) for i in range(3)]
    a, b, c = bits
    counts = [x.bit_count() for x in bits]
    need(sorted(counts) == [5, 5, 9], "missing counts")
    direct = []
    for n in range(0, 1 << 19, 2):
        if ((b & n) | (c & ~n)).bit_count() != ((c & n) | (b & ~n)).bit_count():
            continue
        if ((c & n) | (a & ~n)).bit_count() != ((a & n) | (c & ~n)).bit_count():
            continue
        # Counts for the third color then agree by subtraction.
        direct.append(n)
    groups = [[j for j, c in enumerate(colors) if j and c == i] for i in range(3)]
    generated = []
    for t in range(-5, 6, 2):
        choices = [combinations(g, (s+t)//2) for g, s in zip(groups, counts)]
        generated.extend(sum(1 << j for g in parts for j in g) for parts in product(*choices))
    need(sorted(generated) == direct and len(direct) == 14736, "orientation coverage")
    for d in range(3):
        common = [20 - (i == d) - (19-s)//2 for i, s in enumerate(counts)]
        need(min(common) >= 0 and sum(common) == 40 and
             reduce(xor, (i+1 for i, k in enumerate(common) if k % 2), 0) == d+1, "principal")
    return direct


def rank(columns):
    # Independent elimination, from the least significant bit upward.
    left = list(columns)
    n = 0
    while left:
        v = left.pop()
        if v:
            n += 1
            left = [w ^ v if w & (v & -v) else w for w in left]
    return n


def direct_columns(lay, audit, factor):
    # First factor by division over F4. Second trace by the full cyclic product.
    for i in lay.outside:
        for c in (1, 2):
            first = audit["remainder"]([0]*i + [c], factor)
            trace = [0]*59
            for j in lay.support:
                u = audit["PRODUCT"][c][audit["CONJ"][lay.m[j]+1]]
                trace[(i-j) % 59] ^= u
                trace[(j-i) % 59] ^= audit["CONJ"][u]
            pack = lambda digits: sum(x << (2*k) for k, x in enumerate(digits))
            yield pack(first) | (pack(trace) << 58) | (c << 176)


def ranks(columns, cut):
    parts = [c & ((1 << cut)-1) for c in columns]
    return (rank([c & LOW for c in columns]), rank([c >> 58 for c in parts]),
            rank([c >> 58 for c in columns]), rank(parts), rank(columns))


def inspect(lay, audit, factor, index):
    f, m = lay.f, lay.mask
    need(len(lay.columns) == 80, "free bits")
    colors = [lay.m[j] for j in lay.support]
    signs = orientations(colors)
    xyz = [1, f.omega, 1 ^ f.omega]
    h = max(range(3), key=colors.count)
    dual = f.evaluate(m, -1)

    def functional(x):
        u = f.mul(x, dual)
        return reduce(xor, (f.permute(u, pow(4, i, 59)) for i in range(29)))

    terms = [(m[0] & (1 << j), m[1] & (1 << j)) for j in lay.support]
    ys = [f.evaluate(t, 1) for t in terms]
    # Squaring the lifted sum mod 4 gives mu^2 as the sum of pair products.
    need(f.mul(lay.half, lay.half) == reduce(xor, (f.mul(x,y) for x,y in combinations(ys,2))),
         "half-mask cross-check")
    need(rank(ys) == 18 and rank(ys + [lay.half]) == 19, "zero source")
    need(functional(lay.half) == xyz[2*h % 3], "half trace")
    need([functional(y) for y in ys] == [xyz[2*i % 3] for i in colors], "change trace")
    need(not any(functional(c & LOW) for c in lay.columns), "free trace")

    r = 78 if index in (5,10,15) else 79 if index == 4 else 80
    both = r - int(index in (16,21,38))
    want = (56, 28, 30, both, r)
    need(ranks(lay.columns, 116) == ranks(list(direct_columns(lay, audit, factor)), 176) == want,
         "independent ranks")
    need(len(lay.system.kernel) == 80-r, "kernel")
    tracers = [lay.trace(f.evaluate(t, 2)) for t in terms]
    image = [c >> 58 for c in lay.columns]
    need(rank(image + tracers + [1 << 58, 2 << 58]) == 30, "offset consistency")
    # Every obstruction in the reduced target is in the first 58 bits.
    residuals = [lay.system.reduce(1 << j)[1] for j in range(58)]
    need(rank(residuals) == 88-r and max(residuals) <= LOW, "phase constraints")
    for d in range(3):
        p = lay.prepare(signs[d], d)
        need(not p["zero"] and rank([u >> 40 for u,v in p["cyclic"]]) == 88-r,
             "packet rank")
    return want


def bounds(r):
    q, n = 1 << 29, 1 << (88-r)
    delta = (n-1)*isqrt(4*q)
    return (q+n-delta)//n, (q+1+delta)//n


def main(folder):
    masks, audit, lift = inputs(folder)
    f = lift["Field"](59)
    factor = audit["factor"](59)
    result = Counter(inspect(lift["Layout"](f, m), audit, factor, i) for i,m in enumerate(masks))
    need(result == {(56,28,30,80,80):33, (56,28,30,79,80):3,
                    (56,28,30,79,79):1, (56,28,30,78,78):3}, "rank totals")
    print("equal-deficit shapes", len(masks), "orientations", len(masks)*14736,
          "tasks", len(masks)*14736*3)
    for row, count in sorted(result.items()):
        print("ranks", *row, "shapes", count, "consistent phase interval", *bounds(row[-1]))


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--extension", type=Path, default=HERE)
    main(parser.parse_args().extension)
