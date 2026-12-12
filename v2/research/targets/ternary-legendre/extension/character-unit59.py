"""Frequency signs for unit agreement deviations at period 59."""
from itertools import combinations
from math import comb, isqrt
from pathlib import Path
import argparse
import json
import runpy
import subprocess

HERE = Path(__file__).resolve().parent
base = runpy.run_path(str(HERE/"character-signs59.py"))
need, S, C, B = (base[k] for k in ("need", "S", "C", "B"))


def run(binary, grid, h, lo, hi, bits=()):
    cmd = [str(binary.resolve()), str(h), str(lo), str(hi)]
    data = " ".join(map(str, [*grid, *bits])) + "\n"
    return subprocess.check_output(cmd, input=data, text=True).splitlines()


def control(binary, grid):
    # Two sites of each sign. Brute force all disjoint placements.
    a, b, c, d = 1, 2, 5, 26
    y = [grid[a*k % 59]+grid[b*k % 59]-grid[c*k % 59]-grid[d*k % 59]
         for k in range(1, 30)]
    need(all(4 < abs(v) <= C*S//B-4 for v in y))
    sign = 1 if sum(x > 0 for x in y) <= 14 else -1
    pos = {k for k, x in enumerate(y, 1) if sign*x > 0}
    bits = [int(min(k, 59-k) in pos) for k in (pow(2, j, 59) for j in range(29))]
    t = [S + 2*sum(grid[j*k % 59] for k in pos) for j in range(1, 30)]
    m, r = divmod(118*B*B, C*C)
    threshold = (2*m*C*S + isqrt(4*r*S*S))//B - 8*len(pos)
    doubles = [(1 << i | 1 << j, t[i]+t[j],
                [grid[(i+1)*k % 59]+grid[(j+1)*k % 59] for k in range(1, 30)])
               for i, j in combinations(range(29), 2)]
    trials, hits = set(), set()
    for p, u, x in doubles:
        for n, v, z in doubles:
            if p & n or u-v < threshold:
                continue
            trials.add((p, n))
            if all(abs(i-j) <= C*S//B+4 for i, j in zip(x, z)):
                hits.add((p, n))
    pair = (3, (1 << 4) | (1 << 25))
    need((pair if sign == 1 else pair[::-1]) in hits)
    print("control", len(trials), len(hits))
    for row in run(binary, grid, 2, 0, 0, bits):
        tag, *values = row.split()
        values = tuple(map(int, values))
        if tag == "try":
            trials.remove(values)
        else:
            need(tag == "match" and values[:2] == (len(pos), 1))
            hits.remove(values[2:])
    need(not trials and not hits)


def check(binary, grid, h):
    lo = (59*h*B**2+C**2-1)//(C**2)
    count = {}
    for line in run(binary, grid, h, lo, 14):
        label, *values = line.split()
        need(label == "signs")
        k, visits, possible, trials, coarse, fine = map(int, values)
        need(k not in count and visits*29 == comb(29, k))
        need(visits >= possible > 0 and trials >= possible and trials >= coarse >= fine == 0)
        count[k] = [k, visits, possible, trials, coarse, fine]
    need(set(count) == set(range(lo, 15)))
    rows = [count[k] for k in sorted(count)]
    print(2*h, [sum(x) for x in list(zip(*rows))[1:]])
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("binary", type=Path)
    args = ap.parse_args()
    spec = runpy.run_path(str(HERE/"one-split-spectrum.py"))
    grid = spec["physical_grid"](59)[::3]
    need(S == spec["SCALE"] and len(grid) == 59)
    need(0 < 20*B-C and (20*B-C)**2 < 177*B**2)
    need(len({min(k, 59-k) for k in (pow(2, j, 59) for j in range(29))}) == 29)
    control(args.binary, grid)
    data = json.loads((HERE/"character-unit59.json").read_text())
    need(data == {str(2*h): check(args.binary, grid, h) for h in (8,)})


if __name__ == "__main__":
    main()
