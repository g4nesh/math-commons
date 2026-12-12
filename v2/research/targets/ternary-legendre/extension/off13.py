"""Check affine coincidences between differently named majority colors of a binary quotient."""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from itertools import combinations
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
LIMIT = 9


def config():
    return dict(schema=1,cutoff=LIMIT,sources={**SHORT["sources"](),
                **{k:digest(HERE/k) for k in ("off13.cpp","off13.py")}})


def scales(p):
    reps = [s for s in range(2,p-1) if s<pow(s,-1,p)]
    need(sorted(reps+[pow(s,-1,p) for s in reps])==list(range(2,p-1)),"inverse classes")
    return reps


def dilate(p,s,m):
    return sum(1<<(s*i%p) for i in bits(m))


def complete(r,s,e):
    # L=D_s U, D=L^-1 E and T=L E. Undo the dilation for all lag tests.
    t = dilate(r.p,s,r.image(e))
    g = dilate(r.p,pow(s,-1,r.p),e)
    return e,r.star(r.image(r.star(g))),t


def assess(r,s,word):
    p,h = r.p,r.h
    e,d,t = word
    need(all(0<x<=r.all and x.bit_count()==h for x in word) and not e&(d|t),"masks")
    b,g = r.image(e),r.image(d)
    need((dilate(p,s,b),dilate(p,s,g))==(t,e),"affine correspondence")
    # Swapping the rows, reversing both and swapping the two majority
    # letters carries s to its inverse and restores the original U.
    k = pow(s,-1,p)
    need(complete(r,k,r.star(g))==(r.star(g),r.star(b),dilate(p,k,r.star(d))),
         "inverse representative")
    def digits(a,c):
        return [0 if a>>i&1 else 1 if c>>i&1 else 2 for i in range(p)]
    x,y = digits(e,d),digits(b,g)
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


def parse(r,s,limit,raw):
    rows = []
    first = Counter()
    failed = Counter()
    words = {}
    hits = set()
    exact = set()
    marks = [[],[]]
    half = (1<<(r.p//2))-1
    for line in raw.splitlines():
        tag,*values = line.split()
        record = tuple(map(int,values))
        part = len(rows)
        need(part<2,"extra case")
        if tag=="pair":
            need(record in exact and record not in hits,"unexpected witness")
            hits.add(record)
        elif tag=="word":
            e,d,t = record
            need(e not in words and int((e&half).bit_count()<r.h//2)==part,"duplicate or wrong half")
            skew,lag = assess(r,s,record)
            if skew:
                first[skew] += 1
            elif lag:
                failed[lag] += 1
            else:
                exact.add(record)
            words[e] = (part,skew,lag)
            marks[part].append(e)
        else:
            n,u,v,cut,k,*stats = record
            need(tag=="done" and (n,u,v,cut,k)==(r.p,r.u,s,limit,part),"header")
            nodes,leaves,visits,disjoint,sized,balanced,passed,pairs = stats
            need(nodes>=leaves>=0 and leaves<=visits<=leaves<<limit and
                 visits>=disjoint>=sized>=balanced>=passed>=pairs>=0,"counters")
            need(balanced==len(marks[part]) and
                 passed==sum(not words[e][1] for e in marks[part]) and
                 pairs==sum(words[e][1:]==(0,0) for e in marks[part]),"physical counts")
            rows.append(stats)
    need(len(rows)==2 and exact==hits and (r.p<53 or not hits),"incomplete or positive")
    return dict(scale=s,counts=rows,skew={str(k):n for k,n in first.items()},
                agreements={str(k):n for k,n in failed.items()}),marks,hits


def run(binary,r,s,cutoff):
    return subprocess.check_output([binary,str(r.p),str(r.u),str(s),str(cutoff)],
                                   text=True,close_fds=False)


def small(binary):
    for p in (5,11):
        jobs = balanced = pairs = 0
        for u in range(1,1<<p):
            if not u.bit_count()%2 or any((u&((u<<j)|(u>>(p-j)))).bit_count()%2 for j in range(1,p)):
                continue
            r = Ring(p,u)
            masks = [sum(1<<i for i in c) for c in combinations(range(p),r.h)]
            images = {e:r.image(e) for e in masks}
            for s in range(1,p):
                expected = set()
                for e in masks:
                    t = dilate(p,s,images[e])
                    if t.bit_count()!=r.h or e&t:
                        continue
                    d = next((a for a,y in images.items() if not e&a and dilate(p,s,y)==e),None)
                    if d is not None:
                        expected.add(e)
                checked = []
                for cut in (2,LIMIT):
                    _,parts,hits = parse(r,s,cut,run(binary,r,s,cut))
                    need(set(parts[0]+parts[1])==expected,"small direct completions")
                    checked.append(hits)
                need(checked[0]==checked[1],"small witnesses")
                jobs += 1
                pairs += len(checked[0])
                balanced += len(expected)
        print("controls",p,jobs,balanced,pairs,flush=True)


def rebuild(r,s,entry,parts):
    buf = []
    need(len(parts)==len(entry["counts"])==2,"archive parts")
    for i,masks in enumerate(parts):
        for e in masks:
            e,d,t = complete(r,s,e)
            buf.append(f"word {e} {d} {t}\n")
        summary = " ".join(map(str,entry["counts"][i]))
        buf.append(f"done {r.p} {r.u} {s} {LIMIT} {i} {summary}\n")
    return "".join(buf)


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
                    raw = run(binary,r,s,LIMIT)
                except subprocess.CalledProcessError as err:
                    if "pair " in err.stdout:
                        store(root/"witness.txt",f"{p} {u} {s}\n"+err.stdout)
                    raise
        else:
            raw = rebuild(r,s,previous["cases"][i],archive[i])
        stats,parts,hits = parse(r,s,LIMIT,raw)
        need(not hits and rebuild(r,s,stats,parts)==raw,"inconsistent output")
        if root and not path.exists():
            store(path,raw)
        if binary:
            print("case",p,u,s,i+1,len(reps),sum(map(len,parts)),stats["agreements"],flush=True)
        stream.update(raw.encode())
        cases.append(stats)
        saved.append(parts)
    if root:
        need(len(list(root.glob(f"{p}-{u}-*.txt")))==len(reps),"extra task")
    totals = [sum(col) for col in zip(*(row for entry in cases for row in entry["counts"]))]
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
