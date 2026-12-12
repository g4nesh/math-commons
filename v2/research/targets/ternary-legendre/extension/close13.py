"""Audit small translated differences, their color preimages and physical completions."""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import fcntl
import json
import os
import runpy
import subprocess

HERE = Path(__file__).resolve().parent
INV = runpy.run_path(str(HERE/"close13-inventory.py"))
T,Ring,SHORT = INV["TRANS"],INV["Ring"],INV["SHORT"]
need,bits = INV["need"],INV["bits"]
store,digest,dump = SHORT["store"],SHORT["digest"],SHORT["dump"]
MIN_LAG = 8


def settings():
    names = ("close13.py","close13.cpp","close13-inventory.py","translate13.py")
    return dict(schema=1,min_lag=MIN_LAG,sources={**SHORT["sources"](),
                **{name:digest(HERE/name) for name in names}})


def variables(r,a):
    sites = r.all^a
    if a.bit_count()==r.h-1:
        sites &= sites-1
    return sites


def dimension(r,a,b):
    sites = variables(r,a)
    t = 2*r.h-1-a.bit_count()
    # Reduce equations on the input bits. The top bit stores the right side.
    coeff = r.star(r.u)
    rows = [r.rot(coeff,j)&sites for j in bits(b)]+[sites|((t&1)<<r.p)]
    basis = {}
    for v in rows:
        while v&sites:
            i = (v&sites).bit_length()-1
            if i not in basis:
                basis[i] = v
                break
            v ^= basis[i]
        if v==1<<r.p:
            return 0
    return 1<<(sites.bit_count()-len(basis))


def literal(r,a):
    b = r.image(a)
    counts = [0]*(3+r.p//2)
    t = 2*r.h-1-a.bit_count()
    hits = set()
    def digits(x,f):
        return [0 if x>>i&1 else 1 if f>>i&1 else 2 for i in range(r.p)]
    for f in SHORT["M"]["subsets"](variables(r,a)):
        g = r.image(f)
        if g&b or (f.bit_count()-t)%2:
            continue
        counts[0] += 1
        if f.bit_count()!=t:
            continue
        counts[1] += 1
        if g.bit_count()!=t:
            continue
        counts[2] += 1
        pair = digits(a,f),digits(b,g)
        for j in range(1,r.p//2+1):
            c = Counter((x[(i+j)%r.p]-k)%3 for x in pair for i,k in enumerate(x))
            if [c[i] for i in range(3)]!=[2*r.h-2,2*r.h,2*r.h]:
                break
            counts[2+j] += 1
        else:
            hits.add((a,b,f,g))
    return counts,hits


def run(binary,mode,r,masks):
    return subprocess.check_output([binary,mode,str(r.p),str(r.u)],text=True,
            input="".join(f"{a}\n" for a in masks),close_fds=False)


def parse(r,raw,masks):
    results = []
    hits = set()
    for line in raw.splitlines():
        label,*fields = line.split()
        a,b,*values = map(int,fields)
        need(len(results)<len(masks) and a==masks[len(results)] and b==r.image(a),"case identity")
        if label=="pair":
            need(r.p<=11 and len(values)==2 and (a,b,*values) not in hits,"pending witness")
            hits.add((a,b,*values))
            continue
        need(label=="case" and len(values)==3+r.p//2 and
             values==sorted(values,reverse=True) and values[-1]>=0,"counters")
        need(values[0]==dimension(r,a,b),"linear system coverage")
        need(r.p<=11 or values[-1]==0,"successful case needs review")
        results.append(values)
    need(len(results)==len(masks) and len(hits)==sum(c[-1] for c in results),"case count")
    return results,hits


def controls(binary):
    for p in (5,11):
        units = cases = pairs = 0
        for u in range(1,1<<p):
            if not u.bit_count()%2 or any((u&((u<<j)|(u>>(p-j)))).bit_count()%2 for j in range(1,p)):
                continue
            r = Ring(p,u)
            masks = [a for a in range(1,r.all) if a.bit_count() in (r.h-1,r.h)
                     and sum(bits(a))%p==0 and r.image(a).bit_count()==a.bit_count()]
            expected = []
            hits = set()
            for a in masks:
                counts,witnesses = literal(r,a)
                expected.append(counts)
                hits.update(witnesses)
            for mode in ("solve","join"):
                need(parse(r,run(binary,mode,r,masks),masks)==(expected,hits),"small completion")
            # Compare inversion with every preimage for nonmonomial operators.
            if u.bit_count()!=1:
                for w in range(2,p,2):
                    words = INV["centered"](p,w)
                    _,found = INV["recover"](r,u,words)
                    actual = {(d,a) for a in range(1,r.all) if a.bit_count() in (r.h-1,r.h)
                              and (b:=r.image(a)).bit_count()==a.bit_count()
                              and (d:=a^b).bit_count()==w and sum(bits(d))%p==0}
                    need(set(found)==actual,"small reconstruction")
            units += 1
            cases += len(masks)
            pairs += len(hits)
        need(units=={5:5,11:33}[p],"small units")
        print("controls",p,units,cases,pairs,flush=True)


def obtain(root,binary,path,mode,r,items):
    if path.exists():
        raw = path.read_text()
    else:
        need(binary,"missing case")
        try:
            raw = run(binary,mode,r,items)
        except subprocess.CalledProcessError as exc:
            if "pair " in exc.stdout:
                store(root/"witness.txt",f"{r.p} {r.u}\n"+exc.stdout)
            raise
    results,_ = parse(r,raw,items)
    if not path.exists():
        store(path,raw)
    return raw,results


def group(root,p,u,w,words,binary):
    r = Ring(p,u)
    folder = root/f"{p}-{w}-{u}"
    folder.mkdir(exist_ok=True)
    stream = sha256()
    totals = {str(k):[0]*(3+p//2) for k in (r.h-1,r.h)}
    dims = {k:Counter() for k in totals}
    cases = []
    audits = []
    selected = set()
    for v,shifts in T["plan"](p,u):
        need(not (root/"witness.txt").exists(),"pending witness")
        q = shifts[0]
        m,items = INV["recover"](r,v,words)
        masks = [a for d,a in items]
        raw,records = obtain(root,binary,folder/f"{q:02d}.txt","solve",r,masks)
        stream.update(raw.encode())
        accepted = Counter()
        for (d,a),values in zip(items,records,strict=True):
            b = r.rot(r.image(a),q)
            k = str(a.bit_count())
            need(d==a^b and sum(bits(d))%p==0 and d.bit_count()==w and
                 b.bit_count()==a.bit_count() and k in totals,"translated image")
            dims[k][str(values[0])] += 1
            accepted[k] += 1
            for i,n in enumerate(values):
                totals[k][i] += n
            if k not in selected or values[2+MIN_LAG]:
                audits.append([q,d,a,values])
                selected.add(k)
        cases.append([q,len(shifts),m,*[accepted[k] for k in totals]])
        if binary and q%10==0:
            print("progress",p,u,w,q,len(items),[t[0] for t in totals.values()],flush=True)
    admitted = [a for q,d,a,values in audits]
    raw,joined = obtain(root,binary,folder/"audit.txt","join",r,admitted)
    need(joined==[values for q,d,a,values in audits],"independent join")
    need(len(list(folder.glob("*.txt")))==len(cases)+1,"extra cases")
    print("verified",p,u,w,len(cases),[sum(t.values()) for t in dims.values()],
          len(audits),[sum(col) for col in zip(*totals.values())][:14],flush=True)
    return dict(support=u,operators=cases,totals=totals,spaces=dims,audits=audits,
                stream_sha256=stream.hexdigest(),audit_sha256=sha256(raw.encode()).hexdigest())


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("work",type=Path)
    parser.add_argument("period",type=int,choices=(53,59))
    parser.add_argument("difference",type=int,choices=(2,4,6))
    parser.add_argument("--supports",type=int,nargs="+")
    parser.add_argument("--binary",type=Path)
    parser.add_argument("--controls",action="store_true")
    output = parser.add_mutually_exclusive_group(required=True)
    output.add_argument("--write",type=Path)
    output.add_argument("--compare",type=Path)
    args = parser.parse_args()
    p,w,root = args.period,args.difference,args.work
    binary = args.binary.resolve() if args.binary else None
    need(not args.controls or binary,"controls require a binary")
    supports = SHORT["masks"](p)
    chosen = args.supports or supports
    need(chosen==[u for u in supports if u in chosen],"support selection")
    config = settings()
    root.mkdir(exist_ok=True,parents=True)
    with (root/"search.lock").open("a") as guard:
        fcntl.flock(guard,fcntl.LOCK_EX|fcntl.LOCK_NB)
        os.set_inheritable(guard.fileno(),True)
        need(not (root/"witness.txt").exists(),"pending witness")
        manifest = root/"manifest.json"
        if binary:
            store(manifest,dump(dict(config=config,binary=digest(binary))))
        need(json.loads(manifest.read_bytes())["config"]==config,"work pins")
        if args.controls:
            controls(binary)
        words = INV["centered"](p,w)
        rows = [group(root,p,u,w,words,binary) for u in chosen]
        data = dict(config=config,period=p,difference=w,centered=len(words),rows=rows)
        if args.write:
            store(args.write,dump(data))
        else:
            need(data==json.loads(args.compare.read_bytes()),"receipt mismatch")


if __name__=="__main__":
    main()
