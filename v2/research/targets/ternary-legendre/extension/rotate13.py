"""Check sparse sums with a nontrivial relative alphabet rotation at quotient weight 13."""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from itertools import product
from math import comb
from pathlib import Path
import fcntl
import json
import os
import runpy
import subprocess

HERE = Path(__file__).resolve().parent
T = runpy.run_path(str(HERE/"translate13.py"))
need,bits,Ring,SHORT = T["need"],T["bits"],T["Ring"],T["SHORT"]
dump,store,digest = T["dump"],T["store"],T["digest"]


def config():
    return dict(schema=1,sources={**SHORT["sources"](),
        **{f:digest(HERE/f) for f in ("translate13.py","rotate13.cpp","rotate13.py")}})


def run(binary,r,d):
    return subprocess.check_output([binary,str(r.p),str(r.u),str(d)],text=True,close_fds=False)


def assess(r,word):
    a,b,x,y = word
    u,v = x^a,y^b
    need(all(0<=m<=r.all for m in word) and (x|y)==(u|v)==r.all,"nonzero words")
    need((r.image(y),r.image(x^y))==(u,v),"quotient")
    need(sum(bits(a|b))%r.p==0,"translation")
    def digits(s,t):
        return [0 if not t>>i&1 else 1 if not s>>i&1 else 2 for i in range(r.p)]
    pair = digits(x,y),digits(u,v)
    for i,row in enumerate(pair):
        need([row.count(j) for j in range(3)]==[r.h-(j==i) for j in range(3)],"deficiency")
    physical = True
    for j in range(1,r.p):
        c = Counter((row[(i+j)%r.p]-v)%3 for row in pair for i,v in enumerate(row))
        if c[1]!=c[2]:
            return False,False
        physical &= c[0]==2*r.h-2
    return True,physical


def parse(raw,r,d):
    *lines,last = raw.splitlines()
    name,*fields = last.split()
    p,v,t,r0,r1,*values = map(int,fields)
    need(name=="done" and (p,v,t)==(r.p,r.u,d),"task parameters")
    need(0<=r0<=r.all and 0<=r1<=r.all and r0^r.image(r1)==1 and
         r1==r.image(r0^r1),"binary inverse")
    sets,labeled,nonzero,both,balanced,skew,pairs = values
    need(sets*p==comb(p,d) and labeled==sets*((3**d-(-1)**d)//4) and
         labeled>=nonzero>=both>=balanced>=skew>=pairs>=0,"coverage")
    exact = set()
    words = set()
    hits = set()
    found = 0
    for line in lines:
        tag,*fields = line.split()
        word = tuple(map(int,fields))
        if tag=="word":
            need(word not in words and (word[0]|word[1]).bit_count()==d,"word identity")
            ok,hit = assess(r,word)
            found += ok
            if hit:
                exact.add(word)
            words.add(word)
        else:
            need(tag=="pair" and word not in hits,"tag")
            hits.add(word)
    need(len(words)==balanced and found==skew and hits==exact and len(hits)==pairs,"word counts")
    return [r0,r1,*values],sorted(words)


def controls(binary):
    # Visit every ternary X with value 1 at the trivial root, independently
    # of support generation, the inverse and the split by color sum.
    for p in (5,11):
        inputs = []
        for row in product((1,2,3),repeat=p):
            x,y = (sum(1<<i for i,c in enumerate(row) if c&b) for b in (1,2))
            if x.bit_count()%2 and not y.bit_count()%2:
                inputs.append((x,y))
        singular = operators = total = pairs = 0
        distances = range(2,min(p,8))
        centered = {m:m.bit_count() for m in range(1,1<<p) if sum(bits(m))%p==0 and
                    m.bit_count() in distances}
        for u in range(1,1<<p):
            if not u.bit_count()%2 or any((u&((u<<j)|(u>>(p-j)))).bit_count()%2 for j in range(1,p)):
                continue
            r = Ring(p,u)
            if 1^u^r.image(u)==r.all:
                singular += 1
                continue
            images = [r.image(x) for x in range(r.all+1)]
            nonzero,both = Counter(),Counter()
            expected = {d:set() for d in distances}
            for x,y in inputs:
                z,t = images[y],images[x^y]
                a,b = x^z,y^t
                d = centered.get(a|b)
                if not d:
                    continue
                nonzero[d] += 1
                if z|t!=r.all:
                    continue
                both[d] += 1
                if (x.bit_count(),y.bit_count(),z.bit_count(),t.bit_count())==(
                      2*r.h-1,2*r.h,2*r.h,2*r.h-1):
                    expected[d].add((a,b,x,y))
            for d in distances:
                counts,words = parse(run(binary,r,d),r,d)
                need(counts[4:6]==[nonzero[d],both[d]] and set(words)==expected[d],"small census")
                total += len(words)
                pairs += counts[-1]
            operators += 1
        need(operators+singular=={5:5,11:33}[p],"unitary control count")
        print("controls",p,operators,"singular",singular,"balanced",total,"pairs",pairs,flush=True)


def group(root,p,u,d,binary):
    stream = sha256()
    cases = []
    finals = []
    for v,shifts in T["plan"](p,u):
        need(not (root/"witness.txt").exists(),"pending witness")
        r = Ring(p,v)
        q = shifts[0]
        file = root/f"{p}-{d}-{u}-{q:02d}.txt"
        if file.exists():
            raw = file.read_text()
        else:
            need(binary,"missing checkpoint")
            try:
                raw = run(binary,r,d)
            except subprocess.CalledProcessError as exc:
                if "pair " in exc.stdout:
                    store(root/"witness.txt",f"{p} {v} {d}\n"+exc.stdout)
                raise
        stats,words = parse(raw,r,d)
        need(not stats[-1],"positive result requires review")
        stream.update(raw.encode())
        if not file.exists():
            store(file,raw)
        cases.append([q,len(shifts),*stats])
        finals.extend([q,*word] for word in words)
        if binary and q%10==0:
            print("progress",p,d,u,q,stats[4:],flush=True)
    need(len(list(root.glob(f"{p}-{d}-{u}-*.txt")))==len(cases),"extra task")
    totals = [sum(col) for col in zip(*(c[4:] for c in cases))]
    print("verified",p,d,u,len(cases),totals,flush=True)
    return dict(support=u,cases=cases,totals=totals,balanced=finals,sha256=stream.hexdigest())


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("work",type=Path)
    parser.add_argument("period",type=int,choices=(53,59))
    parser.add_argument("distance",type=int,choices=(5,6,7))
    parser.add_argument("--supports",type=int,nargs="+")
    parser.add_argument("--binary",type=Path)
    parser.add_argument("--controls",action="store_true")
    output = parser.add_mutually_exclusive_group(required=True)
    output.add_argument("--write",type=Path)
    output.add_argument("--compare",type=Path)
    args = parser.parse_args()
    root,p,d = args.work,args.period,args.distance
    root.mkdir(exist_ok=True,parents=True)
    binary = args.binary.resolve() if args.binary else None
    supports = SHORT["masks"](p)
    chosen = args.supports or supports
    need(chosen==[u for u in supports if u in chosen],"support selection")
    need(not args.controls or binary,"controls require executable")
    with (root/"search.lock").open("a") as guard:
        fcntl.flock(guard,fcntl.LOCK_EX|fcntl.LOCK_NB)
        os.set_inheritable(guard.fileno(),True)
        need(not (root/"witness.txt").exists(),"pending witness")
        manifest = root/"manifest.json"
        pins = config()
        if binary:
            store(manifest,dump(dict(config=pins,binary=digest(binary))))
        need(json.loads(manifest.read_bytes())["config"]==pins,"input configuration")
        if args.controls:
            controls(binary)
        rows = [group(root,p,u,d,binary) for u in chosen]
        print("total",p,d,[sum(col) for col in zip(*(r["totals"] for r in rows))],flush=True)
        data = dict(config=pins,period=p,distance=d,rows=rows)
        if args.write:
            store(args.write,dump(data))
        else:
            need(data==json.loads(args.compare.read_bytes()),"receipt mismatch")


if __name__=="__main__":
    main()
