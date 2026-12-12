"""Enumerate translates of a differently named majority color at quotient weight 13."""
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
LIMIT = 7


def config():
    return dict(schema=1,cutoff=LIMIT,sources={**SHORT["sources"](),
                **{f:digest(HERE/f) for f in ("translate13.cpp","translate13.py")}})


def plan(p,u):
    r = Ring(p,u)
    need(u.bit_count()==13,"weight")
    shifts = {r.rot(u,q):q for q in range(p)}
    remaining = set(range(p))
    classes = []
    while remaining:
        first = min(remaining)
        mask = r.rot(u,first)
        orbit = {sum(1<<(i*s%p) for i in bits(mask)) for s in range(1,p)}
        group = sorted(shifts[y] for y in orbit if y in shifts)
        need(set(group)<=remaining and first==group[0],"dilation orbit")
        remaining.difference_update(group)
        classes.append((mask,group))
    return classes


def images(r,e):
    # For a match of X_0 with Y_1 the two remaining masks are X_1,Y_0.
    return e,r.star(r.image(r.star(e))),r.image(e)


def canonical(p,e):
    value = minimum = 0
    start = 0
    for i in range(p-1):
        value += p*(e>>i&1)-e.bit_count()
        if value<minimum:
            minimum,start = value,i+1
    return start==0


def assess(r,e,d,t):
    """Return the first obstructing odd moment or zero, and the exact pair flag."""
    p,h = r.p,r.h
    need(all(0<x<=r.all and x.bit_count()==h for x in (e,d,t)) and not e&(d|t),"partition")
    need((r.image(e),r.image(d))==(t,e) and canonical(p,e),"images or translation")
    if (sum(bits(d))-sum(bits(t)))%p:
        return 1,False
    delta = [(r.rot(e,j)&d).bit_count()-(r.rot(e,j)&t).bit_count() for j in range(p)]
    for k in range(3,p-1,2):
        if sum(x*pow(i,k,p) for i,x in enumerate(delta))%p:
            return k,False
    need(delta[1:]==delta[:0:-1],"moment test unresolved")
    def digits(a,b):
        return [0 if a>>i&1 else 1 if b>>i&1 else 2 for i in range(p)]
    pair = digits(e,d),digits(t,e)
    for j in range(1,p):
        counts = Counter((x[(i+j)%p]-c)%3 for x in pair for i,c in enumerate(x))
        need(counts[1]==counts[2],"skew mismatch")
        if counts[0]!=2*h-2:
            return 0,False
    return 0,True


def invoke(binary,p,v,limit):
    return subprocess.check_output([binary,str(p),str(v),str(limit)],text=True,close_fds=False)


def check(r,limit,raw):
    *lines,last = raw.splitlines()
    fields = last.split()
    need(fields[:4]==["done",str(r.p),str(r.u),str(limit)],"case parameters")
    nodes,leaves,visits,disjoint,sized,balanced,skew,pairs = stats = list(map(int,fields[4:]))
    need(nodes>=leaves>=0 and leaves<=visits<=leaves<<limit and
         visits>=disjoint>=sized>=balanced>=skew>=pairs>=0,"case counts")
    failures = Counter()
    values = {}
    confirmed = []
    for line in lines:
        tag,*fields = line.split()
        triple = tuple(map(int,fields))
        e,d,t = triple
        if tag=="triple":
            need(e not in values,"duplicate key")
            degree,hit = assess(r,e,d,t)
            failures[degree] += 1
            values[e] = triple
            if hit:
                confirmed.append(triple)
        else:
            need(tag=="pair" and confirmed and confirmed.pop()==triple,"unexpected witness")
    need(len(values)==balanced and failures[0]==skew and not confirmed and len(lines)==balanced+pairs,
         "summary or skew mismatch")
    return stats,values,{str(k):v for k,v in sorted(failures.items())}


def controls(binary):
    for p in (5,11):
        units = count = exact = 0
        for u in range(1,1<<p):
            if not u.bit_count()%2 or any((u&((u<<j)|(u>>(p-j)))).bit_count()%2 for j in range(1,p)):
                continue
            r = Ring(p,u)
            expected = {}
            for sites in combinations(range(p),r.h):
                e = sum(1<<i for i in sites)
                if not canonical(p,e):
                    continue
                e,d,t = images(r,e)
                if e&(d|t) or d.bit_count()!=r.h or t.bit_count()!=r.h:
                    continue
                expected[e] = (e,d,t)
            for limit in (2,7):
                stats,values,_ = check(r,limit,invoke(binary,p,u,limit))
                need(values==expected,"literal subsets")
            units += 1
            count += len(values)
            exact += stats[-1]
        need(units=={5:5,11:33}[p],"small units")
        print("controls",p,units,count,exact,flush=True)


def reconstitute(r,stats,masks):
    need(stats[-1]==0,"positive result")
    lines = ["triple "+" ".join(map(str,images(r,e))) for e in masks]
    lines.append("done "+" ".join(map(str,(r.p,r.u,LIMIT,*stats))))
    return "\n".join(lines)+"\n"


def group(root,p,u,binary,saved=None,archive=None):
    rows = []
    masks = []
    classes = plan(p,u)
    if archive is not None:
        need(len(archive)==len(classes)==len(saved["cases"]),"compressed cases")
    for i,(v,shifts) in enumerate(classes):
        r = Ring(p,v)
        if archive is None:
            need(not (root/"witness.txt").exists(),"pending witness")
            file = root/f"{p}-{u}-{shifts[0]:02d}.txt"
            if file.exists():
                raw = file.read_text()
            else:
                need(binary,"missing checkpoint")
                try:
                    raw = invoke(binary,p,v,LIMIT)
                except subprocess.CalledProcessError as exc:
                    if "pair " in exc.stdout:
                        store(root/"witness.txt",f"{p} {u} {shifts}\n"+exc.stdout)
                    raise
        else:
            raw = reconstitute(r,saved["cases"][i]["counts"],archive[i])
        counts,values,fail = check(r,LIMIT,raw)
        need(not counts[-1],"pause for witness")
        ordered = list(values)
        need(raw==reconstitute(r,counts,ordered),"noncanonical output")
        if archive is None and not file.exists():
            store(file,raw)
        if binary:
            print("shift",p,u,shifts,counts[-3:],fail,flush=True)
        masks.append(ordered)
        rows.append(dict(operator=v,shifts=shifts,counts=counts,moments=fail,
                         sha256=sha256(raw.encode()).hexdigest()))
    totals = [sum(col) for col in zip(*(row["counts"] for row in rows))]
    print("verified",p,u,len(classes),totals[-3:],flush=True)
    return dict(support=u,cases=rows,totals=totals),masks


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("period",type=int,choices=(53,59))
    parser.add_argument("--work",type=Path)
    parser.add_argument("--supports",type=int,nargs="+")
    parser.add_argument("--binary",type=Path)
    parser.add_argument("--controls",action="store_true")
    parser.add_argument("--archive",type=Path)
    parser.add_argument("--pack",action="store_true")
    output = parser.add_mutually_exclusive_group(required=True)
    output.add_argument("--write",type=Path)
    output.add_argument("--compare",type=Path)
    args = parser.parse_args()
    p,root = args.period,args.work
    binary = args.binary.resolve() if args.binary else None
    need(root or (args.archive and args.compare and not args.pack and not binary),"choose work or archive")
    need(not args.controls or binary,"controls need an executable")
    need(not args.pack or args.archive,"missing archive name")
    supports = SHORT["masks"](p)
    chosen = args.supports or supports
    need(chosen==[u for u in supports if u in chosen],"support order")
    settings = config()
    if root:
        root.mkdir(exist_ok=True,parents=True)
        guard = (root/"search.lock").open("a")
        fcntl.flock(guard,fcntl.LOCK_EX|fcntl.LOCK_NB)
        os.set_inheritable(guard.fileno(),True)
        need(not (root/"witness.txt").exists(),"pending witness")
        stamp = root/"manifest.json"
        if binary:
            store(stamp,dump(dict(config=settings,binary=digest(binary))))
        need(json.loads(stamp.read_bytes())["config"]==settings,"work configuration")
    if args.controls:
        controls(binary)
    saved = json.loads(args.compare.read_bytes()) if args.compare else None
    content = None
    if args.archive and not args.pack:
        content = json.loads(gzip.decompress(args.archive.read_bytes()))
        need(len(content)==len(chosen),"archive groups")
    rows = []
    masks = []
    for i,u in enumerate(chosen):
        row,ordered = group(root,p,u,binary,saved["rows"][i] if saved else None,
                            None if root else content[i])
        rows.append(row)
        masks.append(ordered)
    data = dict(config=settings,period=p,rows=rows)
    if args.write:
        store(args.write,dump(data))
    else:
        need(data==saved,"receipt mismatch")
    if args.pack:
        raw = (json.dumps(masks,separators=(",",":"))+"\n").encode()
        if args.archive.exists():
            need(raw==gzip.decompress(args.archive.read_bytes()),"changed archive")
        else:
            with args.archive.open("xb") as f:
                f.write(gzip.compress(raw,mtime=0))
    elif content is not None:
        need(content==masks,"changed masks")
    moments = Counter()
    for row in rows:
        for case in row["cases"]:
            moments.update(case["moments"])
    print("total",p,sum(len(row["cases"]) for row in rows),sum(moments.values()),dict(moments))


if __name__=="__main__":
    main()
