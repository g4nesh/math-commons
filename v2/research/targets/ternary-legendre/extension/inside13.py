"""Audit independent sets for affine majority masks within one row."""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from itertools import combinations
from math import comb
from pathlib import Path
import fcntl
import gzip
import json
import os
import runpy
import subprocess

HERE = Path(__file__).resolve().parent
SHORT = runpy.run_path(str(HERE/"mirror-blocks-run.py"))
Ring,bits = SHORT["M"]["Ring"],SHORT["M"]["bits"]
need,store,dump,digest = [SHORT[k] for k in ("need","store","dump","digest")]


def config():
    return dict(schema=1,sources={**SHORT["sources"](),
                **{k:digest(HERE/k) for k in ("inside13.cpp","inside13.py")}})


def scales(p):
    reps = [s for s in range(2,p-1) if s<pow(s,-1,p)]
    need(sorted(reps+[pow(s,-1,p) for s in reps])==list(range(2,p-1)),"inverse classes")
    return reps


def inventory(p,s):
    length = next(j for j in range(1,p) if pow(s,j,p)==1)
    cycles = (p-1)//length
    need(length>=2 and cycles*length==p-1,"cycle size")
    def multiply(a,b):
        result = [0]*(len(a)+len(b)-1)
        for i,x in enumerate(a):
            for j,y in enumerate(b):
                result[i+j] += x*y
        return result
    cycle = [length*comb(length-i,i)//(length-i) for i in range(length//2+1)]
    half = [1]
    for _ in range(cycles//2):
        half = multiply(half,cycle)
    whole = multiply(half,half)
    edges = 0
    if cycles%2:
        whole = multiply(whole,cycle)
        m = length//2
        half = multiply(half,[comb(m-i+1,i) for i in range((m+1)//2+1)])
        edges = 1 if m==1 else 2
    h = (p+1)//3
    return edges,sum(half[:h+1]),whole[h]


def dilate(p,s,e):
    return sum(1<<(s*j%p) for j in bits(e))


def assess(r,s,e):
    p,h = r.p,r.h
    need(0<e<=r.all and e.bit_count()==h,"mask")
    f = dilate(p,s,e)
    b,g = r.image(e),r.image(f)
    need(not (e&f or b&g) and b.bit_count()==g.bit_count()==h and
         dilate(p,pow(s,-1,p),f)==e,"partitions")
    def digits(mask,other):
        return [0 if mask>>i&1 else 1 if other>>i&1 else 2 for i in range(p)]
    x,y = digits(e,f),digits(b,g)
    miss = 0
    for j in range(1,p):
        c = [0,0,0]
        for w in (x,y):
            for i,v in enumerate(w):
                c[(w[(i+j)%p]-v)%3] += 1
        if c[1]!=c[2]:
            return j,0
        if not miss and c[0]!=2*h-2:
            miss = j
    return 0,miss


def parse(r,s,raw):
    *lines,last = raw.splitlines()
    tag,*values = last.split()
    p,u,scale,edges,a,b,joined,disjoint,balanced,skew,pairs = map(int,values)
    need(tag=="done" and (p,u,scale)==(r.p,r.u,s),"header")
    need(a==b and (edges,a,joined)==inventory(p,s),"independent set inventory")
    need(joined>=disjoint>=balanced>=skew>=pairs>=0,"counters")
    seen = set()
    masks = []
    exact = set()
    hits = set()
    first = Counter()
    failed = Counter()
    for line in lines:
        kind,value = line.split()
        e = int(value)
        if kind=="pair":
            need(e in exact and e not in hits,"unexpected pair")
            hits.add(e)
            continue
        need(kind=="word" and e not in seen,"duplicate or unexpected output")
        seen.add(e)
        masks.append(e)
        j,k = assess(r,s,e)
        if j:
            first[j] += 1
        elif k:
            failed[k] += 1
        else:
            exact.add(e)
    need(exact==hits and (r.p<53 or not hits),"possible pair requires review")
    need(balanced==len(masks) and skew==sum(failed.values())+len(hits) and pairs==len(hits),
         "physical counters")
    return dict(scale=s,edges=edges,half=a,counts=[joined,disjoint,balanced,skew,pairs],
                skew={str(k):n for k,n in first.items()},
                agreements={str(k):n for k,n in failed.items()}),masks,hits


def run(binary,r,s):
    return subprocess.check_output([binary,str(r.p),str(r.u),str(s)],text=True,close_fds=False)


def small(binary):
    for p in (5,11):
        jobs = balanced = pairs = 0
        for u in range(1,1<<p):
            if not u.bit_count()%2 or any((u&((u<<j)|(u>>(p-j)))).bit_count()%2 for j in range(1,p)):
                continue
            r = Ring(p,u)
            masks = [sum(1<<j for j in c) for c in combinations(range(p),r.h)]
            images = {e:r.image(e) for e in masks}
            sets = {}
            for s in range(2,p):
                words = set()
                independent = 0
                for e in masks:
                    f = dilate(p,s,e)
                    if e&f:
                        continue
                    independent += 1
                    b,g = images[e],images[f]
                    if not b&g and b.bit_count()==g.bit_count()==r.h:
                        words.add(e)
                entry,reported,hits = parse(r,s,run(binary,r,s))
                need(entry["counts"][0]==independent and set(reported)==words,"small completions")
                sets[s] = words
                jobs += 1
                balanced += len(words)
                pairs += len(hits)
            for s,v in sets.items():
                need({dilate(p,s,e) for e in v}==sets[pow(s,-1,p)],"inverse representatives")
        print("controls",p,jobs,balanced,pairs,flush=True)


def rebuild(r,s,entry,masks):
    a = entry["half"]
    summary = [r.p,r.u,s,entry["edges"],a,a,*entry["counts"]]
    return "".join(f"word {e}\n" for e in masks)+"done "+" ".join(map(str,summary))+"\n"

def group(root,p,u,binary,previous=None,archive=None):
    r = Ring(p,u)
    reps = scales(p)
    if archive is not None:
        need(len(archive)==len(previous["cases"])==len(reps),"archive coverage")
    stream = sha256()
    cases = []
    saved = []
    for i,s in enumerate(reps):
        if root:
            need(not (root/"witness.txt").exists(),"pending witness")
            path = root/f"{p}-{u}-{s:02d}.txt"
            if path.exists():
                raw = path.read_text()
            else:
                need(binary,"missing checkpoint")
                try:
                    raw = run(binary,r,s)
                except subprocess.CalledProcessError as err:
                    if "pair " in err.stdout:
                        store(root/"witness.txt",f"{p} {u} {s}\n"+err.stdout)
                    raise
        else:
            raw = rebuild(r,s,previous["cases"][i],archive[i])
        stats,parts,hits = parse(r,s,raw)
        need(not hits and rebuild(r,s,stats,parts)==raw,"inconsistent output")
        if root and not path.exists():
            store(path,raw)
        if binary:
            print("case",p,u,s,i+1,len(reps),len(parts),stats["agreements"],flush=True)
        stream.update(raw.encode())
        cases.append(stats)
        saved.append(parts)
    if root:
        need(len(list(root.glob(f"{p}-{u}-*.txt")))==len(reps),"extra task")
    totals = [sum(col) for col in zip(*(entry["counts"] for entry in cases))]
    print("verified",p,u,len(reps),totals[-3:],flush=True)
    return dict(support=u,cases=cases,totals=totals,sha256=stream.hexdigest()),saved


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("period",type=int,choices=(53,59))
    parser.add_argument("--supports",type=int,nargs="+")
    parser.add_argument("--work",type=Path)
    parser.add_argument("--binary",type=Path)
    parser.add_argument("--controls",action="store_true")
    parser.add_argument("--archive",type=Path,required=True)
    output = parser.add_mutually_exclusive_group(required=True)
    output.add_argument("--write",type=Path)
    output.add_argument("--compare",type=Path)
    args = parser.parse_args()
    root,p = args.work,args.period
    binary = args.binary.resolve() if args.binary else None
    need(not args.controls or binary,"controls require binary")
    need(root or (args.compare and not binary),"work or existing receipt")
    supports = SHORT["masks"](p)
    selected = args.supports or supports
    need(selected==[u for u in supports if u in selected],"support order")
    settings = config()
    if root:
        root.mkdir(exist_ok=True,parents=True)
        guard = (root/"search.lock").open("a")
        fcntl.flock(guard,fcntl.LOCK_EX|fcntl.LOCK_NB)
        os.set_inheritable(guard.fileno(),True)
        manifest = root/"manifest.json"
        if binary:
            store(manifest,dump(dict(config=settings,binary=digest(binary))))
        need(json.loads(manifest.read_bytes())["config"]==settings,"work pins")
        need(not (root/"witness.txt").exists(),"pending witness")
    if args.controls:
        small(binary)
    old = json.loads(args.compare.read_bytes()) if args.compare else None
    archive = None
    if not root:
        archive = json.loads(gzip.decompress(args.archive.read_bytes()))
        need(len(old["rows"])==len(archive)==len(selected),"number of groups")
    outputs = [group(root,p,u,binary,old["rows"][i] if old else None,
                     archive[i] if archive else None) for i,u in enumerate(selected)]
    rows,masks = zip(*outputs)
    raw = (json.dumps(masks,separators=(",",":"))+"\n").encode()
    if args.write and not args.archive.exists():
        tmp = args.archive.with_suffix(f".{os.getpid()}.partial")
        with tmp.open("xb") as f:
            f.write(gzip.compress(raw,mtime=0))
        tmp.replace(args.archive)
    need(gzip.decompress(args.archive.read_bytes())==raw,"archive mismatch")
    data = dict(config=settings,period=p,rows=list(rows),archive_sha256=sha256(raw).hexdigest())
    if args.write:
        store(args.write,dump(data))
    else:
        need(data==old,"receipt mismatch")


if __name__=="__main__":
    main()
