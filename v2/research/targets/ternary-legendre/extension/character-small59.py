"""Recheck arithmetic certificates for short character supports at 59."""
from collections import Counter
from pathlib import Path
import argparse
import gzip
import json
import runpy

HERE = Path(__file__).resolve().parent
sites = runpy.run_path(str(HERE/"character-sites59.py"))
four, core, sparse, S, need = (sites[k] for k in ("four", "core", "sparse", "S", "need"))


def compatible_roots(cy, target, value, factors, orientations):
    # The prime over q fixes both the Gauss sum and the zero of W.
    # The cyclotomic test takes only one of u and its global inverse.
    primes = [p for p, x, y in factors]
    covered = set()
    keep = []
    for u in cy["roots"](target, value, primes):
        tau = sum(core["chi"](j)*pow(u, j, value) for j in range(1, 59)) % value
        need((tau*tau+59) % value == 0)
        surviving = orientations.intersection((tau, (-tau) % value))
        if surviving:
            need(covered.isdisjoint(surviving))
            covered.update(surviving)
            keep.append(u)
    need(keep and covered == orientations)
    return keep


def certificate(s, sign, proof, tables, control):
    need(sign in (-1, 1))
    a = [0]*59
    for i, x in s:
        a[i] = a[-i] = sign*x
    value = sparse["norm"](s, sign, tables)
    if control:
        need(value == core["norm"](a))
    if isinstance(proof, int):
        need(four["crt"]["impossibility"](value, proof))
        return "divisor"
    factors, steps = proof
    orientations = set()
    need(core["split"](a, value, factors, orientations) == steps)
    need(len(orientations) == steps[-1])
    if not steps[-1]:
        return ("at59", "at3", "lattice")[steps.index(0)]
    target = [sum(a[i]*a[(j-i) % 59] for i in range(59))+40*a[j]+223*(j == 0)
              for j in range(59)]
    cy = runpy.run_path(str(HERE/"cyclotomic-norm.py"))
    for u in compatible_roots(cy, target, value, factors, orientations):
        gram, _ = cy["lattice"](target, value, u)
        need(not cy["units"](gram))
    return "cyclotomic"


def verify(h, data, stats, candidates):
    need(h in (3, 4, 5) and stats == data["totals"] and len(stats) == 1)
    need(stats[0][0] == h and len(candidates)*2 == stats[0][-1])
    tables = list(four["moduli"]())
    seen, counts = set(), Counter()
    for p, n, sign, proof in data["rows"]:
        candidates.remove((p, n))
        s = sites["coefficients"](p, n)
        why = certificate(s, sign, proof, tables, sign not in seen)
        seen.add(sign)
        counts[why] += 1
    need(dict(counts) == data["counts"])
    need([list(z) for z in sorted(candidates)] == data["remaining"])
    print("Q", 2*h, stats[0], "excluded", dict(counts), "remaining", len(candidates))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("binary", type=Path)
    ap.add_argument("q", type=int, nargs="?", choices=(6, 8, 10))
    args = ap.parse_args()
    need(sorted(sites["SITE"]) == list(range(1, 30)) and 13304**2 < 177*1000**2)
    grid = four["spec"]["physical_grid"](59)[::3]
    need(four["spec"]["SCALE"] == S and len(grid) == 59)
    if args.q is None:
        counts = {3: [126, 327600, 31390, 30870], 4: [819, 10360350, 29194, 27948],
                  5: [4095, 174053880, 2966, 2678]}
        for h, row in counts.items():
            stats, candidates = sites["scan"](args.binary, h, h, grid)
            need(stats == [[h, *row]] and 2*len(candidates) == row[-1])
            print("Q", 2*h, stats[0], "orbits", len(candidates))
        return
    name = HERE/f"character-small59-{args.q}.json.gz"
    data = json.loads(gzip.decompress(name.read_bytes()))
    h = args.q//2
    stats, candidates = sites["scan"](args.binary, h, h, grid)
    verify(h, data, stats, candidates)


if __name__ == "__main__":
    main()
