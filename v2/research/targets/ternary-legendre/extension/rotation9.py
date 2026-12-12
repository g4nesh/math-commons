"""Check forward rotations at distance nine over a range of shifted operators."""
from argparse import ArgumentParser
from itertools import product
from pathlib import Path
import fcntl
import gzip
import json
import os
import runpy

HERE = Path(__file__).resolve().parent
R = runpy.run_path(str(HERE/"rotation8.py"))
OLD,need,store,dump,digest,Ring,bits,parse = [R[k] for k in
    ("OLD","need","store","dump","digest","Ring","bits","parse")]


def controls(binary):
    # Enumerate all ternary X with trivial value 1 and compute P directly.
    p = 11
    inputs = []
    for row in product((1,2,3),repeat=p):
        x,y = (sum(1<<i for i,c in enumerate(row) if c&b) for b in (1,2))
        if x.bit_count()%2 and not y.bit_count()%2:
            inputs.append((x,y))
    centered = {s:s.bit_count() for s in range(1,1<<p)
                if s.bit_count() in (8,9) and sum(bits(s))%p==0}
    operators = singular = 0
    totals = {8:[0,0,0],9:[0,0,0]}
    for u in range(1,1<<p):
        if not u.bit_count()%2 or any((u&((u<<j)|(u>>(p-j)))).bit_count()%2 for j in range(1,p)):
            continue
        r = Ring(p,u)
        if 1^u^r.image(u)==r.all:
            singular += 1
            continue
        cols = [r.image(x) for x in range(r.all+1)]
        both = {8:0,9:0}
        expected = {8:set(),9:set()}
        for x,y in inputs:
            z,w = cols[y],cols[x^y]
            a,b = x^z,y^w
            d = centered.get(a|b)
            if not d or z|w!=r.all:
                continue
            both[d] += 1
            if (x.bit_count(),y.bit_count(),z.bit_count(),w.bit_count())==(7,8,8,7):
                expected[d].add((a,b,x,y))
        for d in (8,9):
            stats,words = parse(OLD["run"](binary,r,d),r,d)
            need(stats[-4]==both[d] and set(words)==expected[d],"period 11")
            for i,count in enumerate((both[d],len(words),stats[-1])):
                totals[d][i] += count
        operators += 1
    need(operators==31 and singular==2,"unitary operators")
    print("direct controls",operators,"singular",singular,totals,flush=True)


def plan(p):
    reference = HERE/f"rotation8-{p}-8.json"
    old = json.loads(reference.read_bytes())
    need(old["config"]==R["config"]() and old["period"]==p and old["distance"]==8,
         "previous configuration")
    supports = OLD["SHORT"]["masks"](p)
    need([r["support"] for r in old["rows"]]==supports,"complete preceding check")
    groups = old["rows"]
    if p==53:
        groups = groups[-1:]+groups[:-1]
    out = []
    for group in groups:
        u = group["support"]
        ops = OLD["T"]["plan"](p,u)
        need(len(ops)==len(group["cases"]),"previous cases")
        for (v,shifts),case in zip(ops,group["cases"]):
            q = shifts[0]
            need(case[:2]==[q,len(shifts)],"shift plan")
            words = [tuple(w) for j,*w in group["balanced"] if j==q]
            out.append((u,q,len(shifts),v,case[2:],words))
    need(len(out)==(323 if p==53 else 236),"operator coverage")
    pins = dict(schema=1,sources={n:digest(HERE/n) for n in
                ("rotation9.cpp","rotation9.py",reference.name)},previous=old["config"])
    return out,pins


def main():
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("period",type=int,choices=(53,59))
    ap.add_argument("--begin",type=int,default=0)
    ap.add_argument("--end",type=int)
    ap.add_argument("--work",type=Path)
    ap.add_argument("--binary",type=Path)
    ap.add_argument("--controls",action="store_true")
    output = ap.add_mutually_exclusive_group(required=True)
    output.add_argument("--write",type=Path)
    output.add_argument("--compare",type=Path)
    a = ap.parse_args()
    p,root = a.period,a.work
    exe = a.binary.resolve() if a.binary else None
    need((root or a.compare) and (not exe or root) and (not a.controls or exe),"options")
    ops,pins = plan(p)
    saved = json.loads(gzip.decompress(a.compare.read_bytes())) if a.compare else None
    end = len(ops) if a.end is None else a.end
    need(0<=a.begin<end<=len(ops),"operator range")
    if root:
        root.mkdir(exist_ok=True,parents=True)
        guard = (root/"worker.lock").open("a")
        fcntl.flock(guard,fcntl.LOCK_EX|fcntl.LOCK_NB)
        os.set_inheritable(guard.fileno(),True)
        need(not (root/"witness.txt").exists(),"pending witness")
        manifest = root/f"manifest-{p}.json"
        if exe:
            store(manifest,dump(dict(config=pins,binary=digest(exe))))
        need(json.loads(manifest.read_bytes())["config"]==pins,"configuration")
    if a.controls:
        controls(exe)
    rows = []
    for i in range(a.begin,end):
        u,q,n,v,prior,control = ops[i]
        r = Ring(p,v)
        if root:
            data,words = R["solve"](root,exe,r,8)
            need(data==prior and words==control,"distance-eight control")
            stats,words = R["solve"](root,exe,r,9)
        else:
            row = saved["rows"][i-a.begin]
            raw = "".join("word "+" ".join(map(str,w))+"\n" for w in row["words"])
            raw += "done "+" ".join(map(str,[p,v,9,*row["stats"]]))+"\n"
            stats,words = parse(raw,r,9)
        need(stats[:2]==prior[:2] and stats[-1]==0,"inverse or witness")
        rows.append(dict(support=u,shift=q,multiplicity=n,operator=v,stats=stats,
                         words=[list(w) for w in words]))
        if exe:
            print("checked",p,i,u,q,v,stats[-4:],flush=True)
    totals = [sum(c) for c in zip(*(r["stats"][2:] for r in rows))]
    result = dict(config=pins,period=p,distance=9,begin=a.begin,end=end,rows=rows,totals=totals)
    if a.compare:
        need(saved==result,"receipt mismatch")
    else:
        raw = json.dumps(result,separators=(",",":"),sort_keys=True).encode()
        if a.write.exists():
            need(gzip.decompress(a.write.read_bytes())==raw,"conflicting receipt")
        else:
            path = a.write.with_suffix(f".{os.getpid()}.pending")
            path.write_bytes(gzip.compress(raw,compresslevel=6,mtime=0))
            path.replace(a.write)
    print("verified",p,a.begin,end,len(ops),totals,flush=True)


if __name__=="__main__":
    main()
