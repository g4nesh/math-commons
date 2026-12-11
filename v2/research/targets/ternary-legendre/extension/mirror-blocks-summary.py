"""Validate and total compact short-block receipts, without replaying the search."""
from argparse import ArgumentParser
from math import comb
from pathlib import Path
import json
import re
import runpy

ROOT = Path(__file__).resolve().parent
SEARCH = runpy.run_path(str(ROOT/"mirror-blocks-run.py"))
need = SEARCH["need"]


def check(path):
    data = json.loads(path.read_bytes())
    p = data["period"]
    n = p//2+1
    limit = data["config"]["limit"]
    need(0 < limit <= p//2 and data["config"] == dict(
        limit=limit, schema=1, sources=SEARCH["sources"]()), "configuration")
    need([r["support"] for r in data["rows"]] == SEARCH["masks"](p), "quotient orbits")
    total = 0
    visits = 0
    counts = {tag:[0]*7 for tag in ("C","S")}
    for row in data["rows"]:
        u = row["support"]
        ring = SEARCH["M"]["Ring"](p, u)
        need(u.bit_count()==13 and ring.dim(ring.all)==n, "fixed code")
        for field in ("inventory_sha256", "cases_sha256"):
            need(re.fullmatch(r"[a-f0-9]{64}", row[field]), "invalid digest")
        dist = row["weights"]
        need(len(dist)==p+1 and dist[0]==1 and dist==dist[::-1] and
             all(type(x) is int and x>=0 for x in dist) and sum(dist)==1<<n, "weights")
        # The dual is exactly the even part. Expand each (1-z)^i (1+z)^(p-i).
        for w in range(p+1):
            coeff = sum(a*(-1)**j*comb(i,j)*comb(p-i,w-j)
                        for i,a in enumerate(dist) if a
                        for j in range(max(0,w+i-p), min(w,i)+1))
            need(coeff==(0 if w%2 else dist[w]<<n), "dual distribution")
        by_weight = row["by_weight"]
        need(set(by_weight)=={str(w) for w in range(1,limit+1) if dist[w]}, "weight keys")
        dims = {int(k):v for k,v in row["dimensions"].items()}
        need(all(n-limit<=d<n and type(v) is int and v>0 for d,v in dims.items()) and
             sum(dims.values())==row["blocks"]==sum(dist[1:limit+1]), "dimension counts")
        total += row["blocks"]
        space = sum(v<<d for d,v in dims.items())
        visits += space
        for tag in counts:
            need(sum(item[tag][0] for item in by_weight.values())<=space, "capacity")
        for key, item in by_weight.items():
            w = int(key)
            need(item.keys()==counts.keys(), "case types")
            for tag, v in item.items():
                need(len(v)==7 and all(type(x) is int and x>=0 for x in v), "counters")
                a,b,c,d,e,f,g = v
                need(a>=b and c>=2*b and c%2==0 and d>=e>=f>=g==0, "lift counts")
                need(d%4==0 and e%2==f%2==0, "sign multiplicities")
                if w%2 and tag=="C":
                    need(not any(v), "odd agreement count")
                counts[tag] = [x+y for x,y in zip(counts[tag],v)]
    print(p, "limit", limit, "blocks", total, "kernel sizes summed", visits)
    for tag,v in counts.items():
        print(tag, *v)
    return counts


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("receipts", nargs="+", type=Path)
    for file in parser.parse_args().receipts:
        check(file)
