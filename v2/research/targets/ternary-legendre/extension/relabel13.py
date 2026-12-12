"""Cover the two relative relabelings that reverse the sign of the lag skew."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from hashlib import sha256
from itertools import combinations
from math import comb
from pathlib import Path
import fcntl
import json
import os
import runpy
import subprocess

HERE = Path(__file__).resolve().parent
I = runpy.run_path(str(HERE/"close13-inventory.py"))
T,bits,Ring = I["TRANS"],I["bits"],I["Ring"]
need,digest,dump,store = [I["SHORT"][f] for f in ("need","digest","dump","store")]


def config():
    src = ("relabel13.cpp","relabel13.py","close13-inventory.py","translate13.py")
    return dict(schema=1,sources={**I["SHORT"]["sources"](),**{f:digest(HERE/f) for f in src}})


def run(binary,r,m,w):
    args = [binary,str(r.p),str(r.u)]
    if m:
        args.extend([str(m),str(w)])
    return subprocess.check_output(args,text=True,close_fds=False)


def test(r,rec,m,w):
    d,e,f,b,g = rec
    p,h = r.p,r.h
    need(all(0<x<=r.all for x in rec[1:]) and not (e&f or b&g) and
         ((e^b)|(f^g)).bit_count()==d,"masks")
    k = e.bit_count()
    need(k in (h-1,h) and f.bit_count()==2*h-1-k,"marked sizes")
    a,c = r.image(e),r.image(f)
    need(not a&c and (a.bit_count(),c.bit_count())==(k,f.bit_count()),"mate sizes")
    if m:
        need((b,g)==(a,r.all^a^c) and (e^a).bit_count()==w and sum(bits(e^a))%p==0,
             "conjugation")
    else:
        need(k==h-1 and (b,g)==(r.star(r.all^a^c),r.star(a)),"rotated reversal")
    # Check every lag on X,Y in their original directions.
    def digits(x,y):
        return [0 if x>>i&1 else 1 if y>>i&1 else 2 for i in range(p)]
    words = digits(e,f),digits(a,c)
    pair = True
    for j in range(1,p):
        t = Counter((x[(i+j)%p]-v)%3 for x in words for i,v in enumerate(x))
        if t[1]!=t[2]:
            return False,False
        pair &= t[0]==2*h-2
    return True,pair


def parse(r,m,w,raw):
    p = r.p
    mode = "C" if m else "R"
    indices = [w,w+1] if m else list(range(1,min(7,p)+1))
    counts = {}
    seen = set()
    accepted = []
    flags = defaultdict(lambda:[0]*3)
    pairs = set()
    tagged = set()
    for line in raw.splitlines():
        tag,*fields = line.split()
        if tag=="word":
            rec = tuple(map(int,fields))
            d = rec[0]
            need(d in indices and d not in counts and rec not in seen,"unexpected candidate")
            seen.add(rec)
            accepted.append(list(rec))
            ok,hit = test(r,rec,m,w)
            if hit:
                pairs.add(rec)
            c = flags[d]
            c[0] += 1
            c[1] += ok
            c[2] += hit
        elif tag=="pair":
            rec = tuple(map(int,fields))
            need(rec in pairs and rec not in tagged,"unexpected witness")
            tagged.add(rec)
        else:
            n,u,d,*c = map(int,fields[1:])
            need(tag=="done" and (fields[0],n,u)==(mode,p,r.u) and d in indices
                 and d not in counts and len(c)==8,"summary")
            need(c[0]>=c[1]>=0 and c[2:]==sorted(c[2:],reverse=True) and c[5:]==flags[d],"counts")
            if m:
                need(c[0]*p==comb(p,w) and c[2]%2==0 and c[3]*2==c[2],"parities")
                if d==w:
                    need(c[2]==c[1]<<w,"unchanged outside count")
                else:
                    n0=p-r.h-w//2
                    need(c[1]==counts[w][1] and n0*c[1]<<w<=c[2]<=((n0+1)*c[1])<<w,
                         "one outside change")
            else:
                need(c[0]==comb(p,d) and c[2]==c[1]*((3**d-(-1)**d)//4),"support coverage")
            counts[d] = c
    need(list(counts)==indices and pairs==tagged and (p<53 or not pairs),"incomplete or positive")
    return [counts[d] for d in indices],accepted


def rebuild(r,m,w,stats,words):
    parts = []
    def add(entry):
        parts.append("word "+" ".join(map(str,entry))+"\n")
    if m:
        for item in words:
            add(item)
    for i,c in enumerate(stats):
        d = (w if m else 1)+i
        if not m:
            for item in words:
                if item[0]==d:
                    add(item)
        parts.append("done "+("C" if m else "R")+" "+" ".join(map(str,[r.p,r.u,d,*c]))+"\n")
    return "".join(parts)


def small(binary):
    for p in (5,11):
        stats = Counter()
        for u in range(1,1<<p):
            if not u.bit_count()%2 or any((u&((u<<j)|(u>>(p-j)))).bit_count()%2 for j in range(1,p)):
                continue
            r = Ring(p,u)
            im = [r.image(i) for i in range(r.all+1)]
            h = r.h
            direct = defaultdict(set)
            for k in (h-1,h):
                for positions in combinations(range(p),k):
                    e = sum(1<<j for j in positions)
                    a = im[e]
                    if a.bit_count()!=k:
                        continue
                    for rest in combinations(bits(r.all^e),2*h-1-k):
                        f = sum(1<<j for j in rest)
                        c = im[f]
                        if a&c or c.bit_count()!=f.bit_count():
                            continue
                        if k==h-1:
                            b,g = r.star(r.all^a^c),r.star(a)
                            d = ((e^b)|(f^g)).bit_count()
                            if 1<=d<=7:
                                direct[0].add((d,e,f,b,g))
                        w = (e^a).bit_count()
                        if w and w<=6 and not sum(bits(e^a))%p:
                            g = r.all^a^c
                            d = ((e^a)|(f^g)).bit_count()
                            if d<=w+1:
                                direct[w].add((d,e,f,a,g))
            for w in ([0] if u==1 else list(range(0,min(7,p),2))):
                m = I["inverse"](r,u) if w else 0
                outputs,words = parse(r,m,w,run(binary,r,m,w))
                need(set(map(tuple,words))==direct[w],"small balanced lists")
                mode = "C" if w else "R"
                stats[mode+"-jobs"] += 1
                stats[mode+"-balanced"] += len(words)
                stats[mode+"-pairs"] += sum(c[-1] for c in outputs)
        print("controls",p,dict(stats),flush=True)


def group(p,u,mode,root,binary,saved):
    r = Ring(p,u)
    operators = [(u,[0])] if mode=="R" else T["plan"](p,u)
    rows = []
    stream = sha256()
    for i,(v,shifts) in enumerate(operators):
        q = shifts[0]
        op = Ring(p,v)
        w = 6 if mode=="C" else 0
        m = I["inverse"](r,v) if w else 0
        if root:
            need(not (root/"witness.txt").exists(),"pending witness")
            file = root/f"{mode}-{p}-{u}-{q:02d}.txt"
            if file.exists():
                raw = file.read_text()
            else:
                need(binary,"missing checkpoint")
                try:
                    raw = run(binary,op,m,w)
                except subprocess.CalledProcessError as e:
                    if "pair " in e.stdout:
                        store(root/"witness.txt",f"{mode} {p} {v}\n"+e.stdout)
                    raise
        else:
            entry = saved["cases"][i]
            raw = rebuild(op,m,w,entry["counts"],entry["words"])
        counts,words = parse(op,m,w,raw)
        need(rebuild(op,m,w,counts,words)==raw,"output order")
        if root and not file.exists():
            store(file,raw)
        rows.append(dict(shift=q,multiplicity=len(shifts),inverse=m,counts=counts,words=words))
        stream.update(raw.encode())
        if binary and q%10==0:
            print("shift",mode,p,u,q,len(words),flush=True)
    totals = [[sum(col) for col in zip(*(entry["counts"][j] for entry in rows))]
              for j in range(len(rows[0]["counts"]))]
    print("verified",mode,p,u,len(rows),[c[5:] for c in totals],flush=True)
    return dict(support=u,cases=rows,totals=totals,sha256=stream.hexdigest())


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("period",type=int,choices=(53,59))
    parser.add_argument("mode",choices=("C","R"))
    parser.add_argument("--work",type=Path)
    parser.add_argument("--binary",type=Path)
    parser.add_argument("--controls",action="store_true")
    output = parser.add_mutually_exclusive_group(required=True)
    output.add_argument("--write",type=Path)
    output.add_argument("--compare",type=Path)
    args = parser.parse_args()
    p,root,mode = args.period,args.work,args.mode
    binary = args.binary.resolve() if args.binary else None
    need((root or (args.compare and not binary)) and (not args.controls or binary),"arguments")
    pins = config()
    if root:
        root.mkdir(exist_ok=True,parents=True)
        guard = (root/"search.lock").open("a")
        fcntl.flock(guard,fcntl.LOCK_EX|fcntl.LOCK_NB)
        os.set_inheritable(guard.fileno(),True)
        manifest = root/"manifest.json"
        if binary:
            store(manifest,dump(dict(config=pins,binary=digest(binary))))
        need(json.loads(manifest.read_bytes())["config"]==pins,"work pins")
    if args.controls:
        small(binary)
    saved = json.loads(args.compare.read_bytes()) if args.compare else None
    rows = [group(p,u,mode,root,binary,saved["rows"][i] if saved else None)
            for i,u in enumerate(I["SHORT"]["masks"](p))]
    data = dict(config=pins,period=p,mode=mode,rows=rows)
    if args.write:
        store(args.write,dump(data))
    else:
        need(saved==data,"receipt mismatch")


if __name__=="__main__":
    main()
