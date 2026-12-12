"""Certify the real frequency sign enumeration at period 59."""
from itertools import permutations, product
from math import comb, isqrt
from pathlib import Path
import argparse
import json
import runpy
import subprocess

HERE = Path(__file__).resolve().parent
S, C, B = 1 << 36, 6696, 1000


def need(ok):
    if not ok:
        raise ArithmeticError("period-59 sign scan")


def run(binary, grid, bits=None):
    cmd = [str(binary.resolve())]
    if bits is not None:
        cmd.append("--control")
    rows = " ".join(map(str, list(grid) + (bits or [])))
    return subprocess.check_output(cmd, input=rows+"\n", text=True).splitlines()


def control(binary, grid):
    # A four-site pattern known to pass the real power bound.
    base = (1, 19, 21, 22)

    def value(k, v):
        a, b, c, d = (grid[k*j % 59] for j in v)
        return 2*(a-b)+c-d

    powers = [value(k, base) for k in range(1, 30)]
    need(all(6 < abs(u) <= C*S//B-6 for u in powers))
    sign = 1 if sum(u > 0 for u in powers) <= 14 else -1
    pos = [k for k, u in enumerate(powers, 1) if sign*u > 0]
    bits = [int(min(k, 59-k) in pos) for k in (pow(2, j, 59) for j in range(29))]
    t = [S + 2*sum(grid[k*j % 59] for k in pos) for j in range(30)]
    x = 59*5*B*B
    m, r = divmod(x, C*C)
    threshold = (2*m*C*S + isqrt(4*r*S*S))//B - 12*len(pos)
    tried, keep = set(), set()
    for a, b, c, d in permutations(range(1, 30), 4):
        if 2*(t[a]-t[b])+t[c]-t[d] < threshold:
            continue
        v = a, b, c, d
        tried.add(v)
        if all(abs(value(k, v)) <= C*S//B+6 for k in range(1, 30)):
            keep.add(v)
    need((base if sign == 1 else (19, 1, 22, 21)) in keep)
    for line in run(binary, grid, bits):
        tag, *tokens = line.split()
        data = tuple(map(int, tokens))
        if tag == "try":
            tried.remove(data)
        else:
            need(tag == "match" and data[:2] == (len(pos), 10) and len(data) == 31)
            keep.remove(tuple(data[2:].index(x)+1 for x in (2, -2, 1, -1)))
    need(not tried and not keep)


def shapes(q):
    # Counts of -2, -1, +1, +2 independently, in that order.
    for a, b, c, d in product(range(q//4+1), range(q+1), range(q+1), range(q//4+1)):
        if 2*a+b == c+2*d and b+c and 4*(a+d)+b+c == q:
            yield a, d


def receipt(lines):
    result = []
    expected = {(k, q, a, d) for q in [18, 20] for k in range(1, 15)
                if 2*k*C*C >= 59*q*B*B for a, d in shapes(q)}
    counts = {}
    k = None
    for line in lines:
        fields = line.split()
        if fields[0] == "signs":
            k, size = map(int, fields[1:])
            need(k not in counts and size*29 == comb(29, k))
            counts[k] = size
        else:
            q, a, d, hits, tried, passed = map(int, fields)
            expected.remove((k, q, a, d))
            need(0 <= hits <= counts[k] and hits <= tried and passed == 0)
            result.append([k, q, a, d, hits, tried, passed])
    need(not expected and set(counts) == {12, 13, 14})
    return {"signs": sorted([k, v] for k, v in counts.items()), "rows": sorted(result)}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("binary", type=Path)
    args = parser.parse_args()
    spec = runpy.run_path(str(HERE/"one-split-spectrum.py"))
    grid = spec["physical_grid"](59)[::3]
    need(S == spec["SCALE"] and len(grid) == 59)
    need(0 < 20*B-C and (20*B-C)**2 < 177*B**2)
    need(len({min(k, 59-k) for k in (pow(2, j, 59) for j in range(29))}) == 29)
    control(args.binary, grid)
    data = receipt(run(args.binary, grid))
    need(data == json.loads((HERE/"character-signs59.json").read_text()))
    for q in [18, 20]:
        rows = [row for row in data["rows"] if row[1] == q]
        print(q, [sum(col) for col in list(zip(*rows))[4:]])


if __name__ == "__main__":
    main()
