"""Audit the saved principal-correction cases by simultaneous row elimination."""
from argparse import ArgumentParser
from pathlib import Path
import json
import runpy

HERE = Path(__file__).resolve().parent
ALIGNED = runpy.run_path(str(HERE/"aligned59.py"))
DIRECT = runpy.run_path(str(HERE/"mirror-colors-audit.py"))
need = ALIGNED["need"]
solve = DIRECT["solve"]


def direct(check,e,t):
    p = check.p
    other = check.all^e
    need(not t or e.bit_count()==check.h,"dense mode requires a common majority")
    # Recover the equations from site labels without using the C++ column bases.
    residues = {i*i%p for i in range(1,p)}
    rows = [(1<<j)^sum(1<<((-j-i)%p) for i in residues) for j in range(p)]
    need(all(not (r&e).bit_count()%2 for r in rows),"nonfixed E")
    counts = [0]*6
    lifts = []
    fixed = solve(other,[(row,0) for row in rows]+[(other,t)])
    if fixed is None:
        return counts,lifts
    lags = [(check.rot(e,j),check.rot(e,p-j)) for j in range(1,p//2+1)]
    for c in fixed:
        if c in (0,other):
            continue
        eq = [(row,(c>>j&1)^t) for j,row in enumerate(rows)]
        if solve(other,eq) is None:
            continue
        counts[0] += 1
        for x,y in lags:
            delta = (c&x).bit_count()-(c&y).bit_count()
            need(not delta%2,"parity")
            eq.append((c&(x^y),delta//2%2))
        fill = solve(other,eq)
        if fill is None:
            continue
        counts[1] += 1
        for f in fill:
            check.inspect(e,c,f,counts)
            lifts.append([c,f])
    return counts,sorted(lifts)


def verify(path):
    data = json.loads(path.read_bytes())
    need(data["config"]==ALIGNED["config"](),"source mismatch")
    inv = json.loads((HERE/"aligned59-inventory.json").read_bytes())
    need([r["period"] for r in data["rows"]]==[11,59],"periods")
    for row,expected in zip(data["rows"],inv["rows"]):
        p = row["period"]
        check = ALIGNED["Check"](p)
        h = check.h
        need(expected["period"]==p and sum(expected["colors"].values())==row["colors"],
             "inventory coverage")
        need(len(bytes.fromhex(row["sha256"]))==32,"digest")
        for e in (h-1,h):
            need(sum(v for n,a,d,v in row["dimensions"] if n==e)==expected["colors"][str(e)],
                 "dimension coverage")
        need(all(n in (h-1,h) and 0<=a<=p//2+1 and 0<=d<=p//2+1 and v>0
                 for n,a,d,v in row["dimensions"]), "dimensions")
        cells = {(n,t):v for n,t,*v in row["totals"]}
        need(cells.keys()=={(h-1,0),(h,0),(h,1)} and len(cells)==len(row["totals"]), "cases")
        for (e,t),v in cells.items():
            x,y,z,bal,skew,pairs = v
            need(x>=y>=0 and z%4==0 and z>=4*y and z>=bal>=skew>=pairs==0,
                 "counters")
            print(p,e,t,*v,flush=True)
        # Every nonzero image word is included except possibly the mask E^c.
        for e in (h-1,h):
            capacity = sum(((1<<d)-1)*v for n,a,d,v in row["dimensions"] if n==e)
            used = sum(v[0] for (n,t),v in cells.items() if n==e)
            need(0<=capacity-used<=expected["colors"][str(e)],"projection capacity")
        seen = set()
        for s in row["samples"]:
            e,t = s["e"],s["dense"]
            key = e.bit_count(),t
            need(0<e<=check.all and key not in seen and key in cells,"sample")
            seen.add(key)
            counts,lifts = direct(check,e,t)
            need(counts==s["counts"] and lifts==s["lifts"] and lifts, "sample replay")
            print("direct",p,e,t,*counts,flush=True)
        need(seen=={k for k,v in cells.items() if v[2]},"sample coverage")


if __name__=="__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("receipt",type=Path)
    verify(parser.parse_args().receipt)
