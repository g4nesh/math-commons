"""A doubled agreement deviation at period 59 with character winding."""
from collections import Counter
from pathlib import Path
import argparse
import json
import runpy
import subprocess

HERE = Path(__file__).resolve().parent
sparse = runpy.run_path(str(HERE/"character-sparse59.py"))
four, core, need, S = (sparse[k] for k in ("four", "core", "need", "S"))


def counts(last):
    # Total weight and sum of squares for positive and negative multisets.
    tab = Counter({(0, 0, 0, 0): 1})
    for _ in range(2, last+1):
        new = tab.copy()
        for (u, a, v, b), size in tab.items():
            for t in (1, 2):
                if a+b+t*t <= 12:
                    new[u+t, a+t*t, v, b] += size
                    new[u, a, v+t, b+t*t] += size
        tab = new
    singles = {(u, a): z for (u, a, v, b), z in tab.items() if v == 0}
    return {(u, a, v, b): [x, y, tab[u, a, v, b]]
            for (u, a), x in singles.items() for (v, b), y in singles.items()
            if u+2 == v and a+b <= 12}


def scan(binary, grid, mode="all"):
    rows = subprocess.check_output([str(binary.resolve()), "8", mode], text=True,
                                   input=" ".join(map(str, grid))+"\n").splitlines()
    return parse(rows, mode)


def parse(rows, mode):
    expected = counts(29 if mode == "all" else 11)
    groups = []
    seen = set()
    local = []
    for line in rows[:-1]:
        label, *raw = line.split()
        vals = tuple(map(int, raw))
        if label == "H":
            need(len(vals) == 29 and vals[0] == 2 and sum(vals) == 0)
            need(max(map(abs, vals)) == 2 and any(x % 2 for x in vals))
            need(sum(x*x for x in vals) <= 16 and vals not in seen)
            seen.add(vals)
            pos = [x for x in vals[1:] if x > 0]
            neg = [-x for x in vals if x < 0]
            local.append((sum(pos), sum(x*x for x in pos), sum(neg), sum(x*x for x in neg)))
        else:
            need(label == "S" and vals[0] == 2)
            key = vals[1:5]
            a, b, coarse, fine = vals[5:]
            u, v, disjoint = expected.pop(key)
            need((a, b) == (u, v) and 0 <= fine <= coarse <= disjoint)
            need(local == [key]*fine)
            local.clear()
            groups.append([*key, a, b, disjoint, coarse, fine])
    need(not expected and not local)
    need(rows[-1] == f"T {sum(g[-2] for g in groups)} {len(seen)}")
    return sorted(groups), seen


def control(binary, grid):
    groups, hits = scan(binary, grid, "control")
    size = n = 0

    def fill(v, total, left):
        if abs(total) > left:
            return
        if len(v) == 11:
            if total == 0:
                yield v
            return
        for i in range(-2, 3):
            if i*i <= left:
                yield from fill(v+(i,), total+i, left-i*i)

    for v in fill((2,), 2, 12):
        size += 1
        if not any(x % 2 for x in v):
            continue
        if all(abs(sum(x*grid[k*i % 59] for i, x in enumerate(v, 1))) <= 12*S+14
               for k in range(1, 30)):
            hits.remove(v+(0,)*18)
            n += 1
    need(size == sum(g[6] for g in groups) and n > 0 and not hits)
    print("control", size, n)


def candidates(hits, grid):
    need(all(sum(x != 0 for x in v) <= 4 or v.count(2)+v.count(-2) == 1
             for v in hits))
    passed = {}
    counts = Counter()
    for v in hits:
        s = tuple((i, x) for i, x in enumerate(v, 1) if x)
        if len(s) <= 4:
            counts["sparse"] += 1
            continue
        m = max(abs(sum(x*grid[i*k % 59] for i, x in s)) for k in range(1, 30))
        d = sum(abs(x) for i, x in s)
        need(m < 7*S)
        if (20*S-m+d)**2 < 177*S*S:
            counts["power"] += 1
        else:
            need((20*S-m-d)**2 > 177*S*S)
            need(v not in passed)
            passed[v] = s
    return passed, counts


def verify(hits, data, grid):
    remaining, totals = candidates(hits, grid)
    tables = list(four["moduli"]())
    controls = set()
    for v, sign, proof in data["rows"]:
        s = remaining.pop(tuple(v))
        need(sign in (-1, 1))
        n = sparse["norm"](s, sign, tables)
        a = [0]*59
        for i, x in s:
            a[i] = a[-i] = sign*x
        if sign not in controls:
            need(core["norm"](a) == n)
            controls.add(sign)
        if isinstance(proof, int):
            need(four["crt"]["impossibility"](n, proof))
            totals["divisor"] += 1
        else:
            factors, counts = proof
            need(core["split"](a, n, factors) == counts and counts[-1] == 0)
            totals[("at59", "at3", "lattice")[counts.index(0)]] += 1
    need(controls == {-1, 1})
    need([list(x) for x in sorted(remaining)] == data["remaining"])
    need(dict(totals) == data["counts"] and sum(totals.values())+len(remaining) == len(hits))
    print(dict(totals), "remaining", len(remaining))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("binary", type=Path)
    ap.add_argument("--control", action="store_true")
    args = ap.parse_args()
    data = json.loads((HERE/"character-double59.json").read_text())
    grid = four["spec"]["physical_grid"](59)[::3]
    need(four["spec"]["SCALE"] == S and len(grid) == 59)
    if args.control:
        control(args.binary, grid)
    groups, hits = scan(args.binary, grid)
    need(groups == data["groups"])
    print("disjoint", sum(g[6] for g in groups), "coarse", sum(g[7] for g in groups),
          "fine", len(hits))
    verify(hits, data, grid)


if __name__ == "__main__":
    main()
