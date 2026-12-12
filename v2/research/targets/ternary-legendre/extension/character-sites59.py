"""Enumerate unit deviations by positive support at period 59."""
from collections import Counter
from math import comb
from pathlib import Path
import argparse
import json
import runpy
import subprocess

HERE = Path(__file__).resolve().parent
sparse = runpy.run_path(str(HERE/"character-sparse59.py"))
four, core, need, S = (sparse[k] for k in ("four", "core", "need", "S"))
MASK = (1 << 29)-1
SITE = [min(k, 59-k) for k in (pow(2, i, 59) for i in range(29))]


def rotate(m, j):
    return ((m >> j) | (m << (29-j))) & MASK


def normalized(p, n):
    return min((rotate(p, j), rotate(n, j)) for j in range(29))


def coefficients(p, n):
    return tuple(sorted((k, ((p >> i) & 1)-((n >> i) & 1))
                        for i, k in enumerate(SITE) if (p | n) >> i & 1))


def parse(lines, low, high, grid):
    raw, totals = set(), {}
    for line in lines:
        tag, *fields = line.split()
        h, *row = map(int, fields)
        need(low <= h <= high)
        if tag == "S":
            reps, pairs, coarse, fine = row
            need(h not in totals and reps*29 == comb(29, h))
            need(pairs == reps*comb(29-h, h) and pairs >= coarse >= fine >= 0)
            totals[h] = [h, *row]
        else:
            p, n = row
            need(tag == "H" and 0 < p <= MASK and 0 < n <= MASK and not p & n)
            need(p.bit_count() == n.bit_count() == h and (p, n) not in raw)
            need(normalized(p, n) == (p, n))
            s = coefficients(p, n)
            peak = max(abs(sum(x*grid[j*k % 59] for j, x in s)) for k in range(1, 30))
            need(peak < 7*S and (20*S-peak-2*h)**2 > 177*S*S)
            raw.add((p, n))
    counts = Counter(p.bit_count() for p, n in raw)
    need(set(totals) == set(range(low, high+1)))
    need(all(counts[h] == totals[h][-1] for h in totals))
    reps = set()
    for p, n in raw:
        other = normalized(n, p)
        need(other != (p, n) and other in raw)
        if (p, n) < other:
            reps.add((p, n))
    need(len(raw) == 2*len(reps))
    return [totals[h] for h in sorted(totals)], reps


def scan(binary, low, high, grid):
    result = subprocess.check_output([str(binary.resolve()), str(low), str(high)],
                                     text=True, input=" ".join(map(str, grid))+"\n")
    return parse(result.splitlines(), low, high, grid)


def control(binary, grid):
    # Independent four-site classification in physical coordinates.
    stats, keep = scan(binary, 2, 2, grid)
    for shape in four["shapes"]():
        peak = four["peak"](shape, grid)
        if (20*S-peak+4)**2 < 177*S*S:
            continue
        need((20*S-peak-4)**2 > 177*S*S)
        a, b, c, d = (1 << SITE.index(i) for i in shape)
        keep.remove(min(normalized(a|b, c|d), normalized(c|d, a|b)))
    need(not keep and stats[0][-1] == 2*1737)
    print("control", stats[0])


def verify(data, reps):
    tables = list(four["moduli"]())
    need(len(data["rows"]) == len(reps))
    counts = Counter()
    checked = set()
    for p, n, sign, proof in data["rows"]:
        reps.remove((p, n))
        s = coefficients(p, n)
        need(sign in (-1, 1))
        a = [0]*59
        for i, x in s:
            a[i] = a[-i] = sign*x
        target = sparse["norm"](s, sign, tables)
        if sign not in checked:
            need(core["norm"](a) == target)
            checked.add(sign)
        if isinstance(proof, int):
            need(four["crt"]["impossibility"](target, proof))
            counts["divisor"] += 1
        else:
            factors, steps = proof
            need(core["split"](a, target, factors) == steps and steps[-1] == 0)
            counts[("at59", "at3", "lattice")[steps.index(0)]] += 1
    need(not reps and dict(counts) == data["counts"])
    print("arithmetic", dict(counts))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("binary", type=Path)
    args = ap.parse_args()
    need(sorted(SITE) == list(range(1, 30)))
    grid = four["spec"]["physical_grid"](59)[::3]
    need(four["spec"]["SCALE"] == S and len(grid) == 59)
    need(13304**2 < 177*1000**2)
    control(args.binary, grid)
    stats, reps = scan(args.binary, 6, 7, grid)
    data = json.loads((HERE/"character-sites59.json").read_text())
    need(stats == data["totals"])
    print("scan", stats)
    verify(data, reps)


if __name__ == "__main__":
    main()
