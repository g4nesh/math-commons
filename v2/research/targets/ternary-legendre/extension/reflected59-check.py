"""Validate the inventories and any certified subsets of the period-59 reflection search."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from math import comb
import json
import re
import runpy

HERE = Path(__file__).resolve().parent
WORKER = runpy.run_path(str(HERE/"reflected59.py"))
SUPPORTS, need = WORKER["SUPPORTS"], WORKER["need"]
TOTALS = {19: (40060020,388724,197336,206923890688),
          20: (80120040,1551823,1551823,813615284224)}


def sites(a):
    return [i for i in range(59) if a >> i & 1]


def moment(mask):
    points = sites(mask)
    center = sum(points)*pow(len(points),-1,59) % 59
    return sum((i-center)**2 for i in points) % 59


def check_sample(line, u, k):
    label, *values = line.split()
    a,b,d,*counts = map(int,values)
    need(label == "case" and 0 < a < 1<<59 and a.bit_count() == b.bit_count() == k, "mask")
    need(a == sum(1 << (-i % 59) for i in sites(a)), "centered reflection")
    image = 0
    offsets = sites(u)
    for i in sites(a):
        for j in offsets:
            image ^= 1<<((i+j)%59)
    need(image == b, "convolution")
    if k == 19:
        need(pow(-moment(a)-moment(b),29,59) in (0,1), "centered moment")
    free = sites(((1<<59)-1)^a)[int(k==19):]
    pivots = {}
    for x in free:
        col = (1<<59) | (sum(1<<((x+j)%59) for j in offsets) & b)
        while col:
            j = col.bit_length()-1
            if j not in pivots:
                pivots[j] = col
                break
            col ^= pivots[j]
    rhs = (1<<59) if k==20 else 0
    while rhs:
        j = rhs.bit_length()-1
        need(j in pivots, "inconsistent system")
        rhs ^= pivots[j]
    need(len(free)-len(pivots)==d and counts[0]==1<<d and len(counts)==32 and
         counts==sorted(counts,reverse=True) and counts[-1]==0, "sample counters")
    return d


def load(path, stage):
    obj = json.loads(path.read_bytes())
    need(obj.keys()=={"schema","sources","stage","groups"} and obj["schema"]==1 and
         obj["stage"]==stage and obj["sources"]==WORKER["pins"](), "receipt identity")
    return obj["groups"]


def inventory(k):
    rows = load(HERE/f"reflected59-inventory-{k}.json", "inventory")
    need([r["support"] for r in rows] == SUPPORTS, "operator list")
    totals = [0]*4
    index = {}
    for r in rows:
        u = r["support"]
        need(r["weight"]==k and comb(29,k//2)==r["centered"]>=r["output_weight"]>=r["admitted"]
             and r["inconsistent"]==0 and re.fullmatch("[0-9a-f]{64}", r["inventory_sha256"]),
             "inventory counts")
        need(k==19 or r["admitted"]==r["output_weight"], "unjustified majority filter")
        dims = {int(d):n for d,n in r["dimensions"].items()}
        sample = r["controls"]
        need(sha256(("\n".join(sample)+"\n").encode()).hexdigest()==r["controls_sha256"],
             "control digest")
        need({check_sample(s,u,k) for s in sample}==set(dims), "sample dimension coverage")
        need(sum(dims.values())==r["admitted"] and min(dims)>=39-k and min(dims.values())>0,
             "dimension counts")
        size = sum((1<<d)*n for d,n in dims.items())
        index[u] = (r,size)
        for i,x in enumerate((r["centered"],r["output_weight"],r["admitted"],size)):
            totals[i] += x
    need(tuple(totals)==TOTALS[k], "family totals")
    print("inventory", k, "centered, correct weight, admitted, assignments", *totals)
    return index


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("receipts", nargs="*", type=Path, help="disjoint --write completion receipts")
    args = parser.parse_args()
    grids = {k:inventory(k) for k in TOTALS}
    tested = {k:set() for k in TOTALS}
    totals = {k:[0]*32 for k in TOTALS}
    for path in args.receipts:
        groups = load(path, "complete")
        need(groups, "empty completion receipt")
        for row in groups:
            k,u = row["weight"], row["support"]
            target, size = grids[k][u]
            counts = row.pop("counters")
            need(re.fullmatch("[0-9a-f]{64}",row.pop("cases_sha256")) and row==target and
                 u not in tested[k], "changed or repeated inventory")
            need(len(counts)==32 and counts[0]==size and counts[-1]==0 and
                 counts==sorted(counts,reverse=True), "completion counts")
            tested[k].add(u)
            totals[k]=[a+b for a,b in zip(totals[k],counts)]
    for k in tested:
        print("completed supports", k, sorted(tested[k]), "outside receipts", sorted(set(SUPPORTS)-tested[k]))
        if tested[k]:
            print("totals", totals[k])


if __name__ == "__main__":
    main()
