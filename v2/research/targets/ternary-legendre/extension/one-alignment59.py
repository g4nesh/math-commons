"""Verify the normalized single-alignment weight distribution and its witnesses."""
from argparse import ArgumentParser
from collections import Counter
from pathlib import Path
from functools import reduce
from operator import xor
import runpy
import subprocess

HERE = Path(__file__).resolve().parent
B = runpy.run_path(str(HERE/"binary-unitary-census59.py"))
G = runpy.run_path(str(HERE/"primitive-zero-quotients59.py"))
add, require = G["add"], G["require"]


def multiply(a, b):
    p = len(a)
    require(p == len(b), "different periods")
    table = G["MUL"]
    return bytes(reduce(xor, (table[x][b[(j-i) % p]] for i, x in enumerate(a)), 0)
                 for j in range(p))


def quotient(p, mask, phase):
    squares = {i*i % p for i in range(1, p)}
    e = bytes(1 if i == 0 else 2 if i in squares else 3 for i in range(p))
    f = bytes(G["MUL"][x][x] for x in e)
    v = bytes((mask >> i) & 1 for i in range(p))
    one = bytes([1]+[0]*(p-1))
    part = multiply(f, v)
    u = add(add(e, part), bytes([phase]*p))
    adjoint = bytes(G["MUL"][u[-i]][u[-i]] for i in range(p))
    require(multiply(u, adjoint) == one and reduce(xor, u, 0) == phase, "Hermitian unit")
    require(multiply(e, u) == e and multiply(f, u) == part, "primitive components")
    return (p-u.count(0), p-add(u, one).count(0))


def literal(p):
    excluded = B["low_orders"](p)
    counts, least = Counter(), {}
    for mask in range(1 << p):
        if mask in excluded or not B["unit"](mask, p):
            continue
        for phase in (1, 2, 3):
            key = (phase, *quotient(p, mask, phase))
            counts[key] += 1
            least.setdefault(key, mask)
    return counts, least


def audit(text, p):
    n = (1 << ((p-1)//2))+1-3*p
    header, *rows = text.splitlines()
    require(header == f"p {p} components {n}", "header")
    excluded = B["low_orders"](p)
    counts, least = Counter(), {}
    for row in rows:
        phase, w, d, count, mask = map(int, row.split())
        key = phase, w, d
        require(phase in (1, 2, 3) and 0 < w <= p and w % 2 and abs(d-w) <= 1 and
                0 < count <= n and key not in counts, "bin fields")
        require(0 < mask < (1 << p) and mask not in excluded and B["unit"](mask, p), "binary lift")
        require(quotient(p, mask, phase) == (w, d), "bin witness")
        if p == 59:
            require(count % 29 == 0 and d >= 14, "square orbit or code minimum")
        counts[key] = count
        least[key] = mask
    require(list(counts) == sorted(counts), "row order")
    if p < 59:
        require((counts, least) == literal(p), "literal binary traversal")

    # Each coordinate of F V has zero multiplicity z and multiplicity t for
    # each nonzero value. The binary lift is J + F V + conjugate(F V).
    binary = B["total_weight"](p)-p
    t = (n-binary)//2
    z = n-3*t
    require(z+t == binary and min(z, t) >= 0, "trace count")
    for phase in (1, 2, 3):
        sub = {(w, d): count for (v, w, d), count in counts.items() if v == phase}
        require(sum(sub.values()) == n, "group order")
        equal = 1 if phase == 1 else (p-1)//2
        expected = p*n - equal*z - (p-equal)*t
        require(sum(w*c for (w, d), c in sub.items()) == expected, "weight moment")
        require(sum(d*c for (w, d), c in sub.items()) == expected+(z-t if phase == 1 else 0),
                "difference moment")
        if phase == 3:
            require(sub == {(w,d): c for (v,w,d),c in counts.items() if v == 2}, "adjoint")
        if sub:
            low = min(w for w, d in sub)
            first = {d: c for (w, d), c in sub.items() if w == low}
            if p == 59:
                require({w for w, d in sub} == set(range(25, 60, 2)), "support spectrum")
                require(first == ({24: 58, 26: 232} if phase == 1 else {26: 29}),
                        "minimum support multiplicities")
                require(min(d for w, d in sub) == min(first), "minimum difference")
            print(p, "phase", phase, "components", n, "weight", low, "to", max(w for w, d in sub),
                  "minimum count", sum(first.values()), "minimum difference weight", min(first))
    return counts


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("receipt", type=Path)
    parser.add_argument("--binary", type=Path, help="run both C++ traversals including small controls")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if args.write and not args.binary:
        parser.error("creating a receipt requires --binary")
    if args.binary:
        for p in (11, 19, 59):
            def run(mode):
                return subprocess.check_output([args.binary.resolve(), str(p), mode],
                                               text=True, close_fds=False)
            text = run("walk")
            require(text == run("cosets"), "traversals disagree")
            audit(text, p)
        if args.write:
            with args.receipt.open("x") as f:
                f.write(text)
        else:
            require(text == args.receipt.read_text(), "different receipt")
    else:
        audit(args.receipt.read_text(), 59)


if __name__ == "__main__":
    main()
