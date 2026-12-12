"""Check two opposite traversals of the completions for a conjugate reversal."""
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
I = runpy.run_path(str(HERE/"conjugate13-inventory.py"))
Ring,bits,need = I["Ring"],I["bits"],I["need"]
digest,dump,store = I["digest"],I["dump"],I["store"]
INV = "conjugate13-inventory.json"


def config():
    return dict(schema=1,sources={f:digest(HERE/f) for f in (INV,"conjugate13.cpp","conjugate13.py")})


def run(binary,r,mode,keys):
    return subprocess.check_output([binary,str(r.p),str(r.u),str(mode)],text=True,
              input="".join(f"{h} {t}\n" for h,t in keys),close_fds=False)


def independent(r,h,t):
    common = r.all^(h|t)
    dim = r.dim(common)
    n = h.bit_count()//2
    # Count soluble restrictions independently from high pivots.
    span = {}
    def residual(v):
        while v and v.bit_length() in span:
            v ^= span[v.bit_length()]
        return v
    for j in bits(common):
        v = residual(r.k[j])
        if v:
            span[v.bit_length()] = v
    possible = 0
    for selected in combinations(bits(h^(h&-h)),n-1):
        z = h&-h
        z |= sum(1<<j for j in selected)
        possible += not residual(h^z^r.star(r.image(z)))
    return [dim,comb(2*n-1,n-1),possible,possible<<dim]


def parse(raw,r,mode,keys):
    rows = {}
    hits = defaultdict(set)
    for line in raw.splitlines():
        tag,*fields = line.split()
        h,t,*values = map(int,fields)
        key = h,(t^h if mode else t)
        need(len(rows)<len(keys) and key==keys[len(rows)],"case order")
        if tag=="pair":
            need(r.p<=11 and len(values)==2 and tuple(values) not in hits[key],"witness")
            hits[key].add(tuple(values))
            continue
        need(tag=="done" and len(values)==8+r.p//2 and all(n>=0 for n in values),"record")
        dim,orient,possible,visited,sized,solved,assignments,*late = values
        need(orient>=possible and visited==possible<<dim and visited>=sized>=solved and
             assignments>=solved and assignments>=late[0] and late==sorted(late,reverse=True)
             and late[-1]==len(hits[key]),"totals")
        rows[key] = values,hits[key]
    need(len(rows)==len(keys),"missing output")
    return rows


def checked(r,key,left,right):
    h,t = key
    a,x = left
    b,y = right
    need(a[:8]==b[:8] and a[-1]==b[-1],"different solution totals")
    if r.p>11:
        need(a[:4]==independent(r,h,t),"first system counts")
    # Exchange X and P, then conjugate both. F maps to P's third mask.
    need({(e^h,r.all^(e^h)^(f^t)) for e,f in x}==y,"inconsistent pairs")
    return [*a,b[8:]]


def literal(r,keys):
    """Enumerate all balanced ternary inputs and count on the original two rows."""
    p,h = r.p,r.h
    image = [r.image(i) for i in range(1<<p)]
    star = [r.star(i) for i in range(1<<p)]
    counts = {k:[0]*(1+p//2) for k in keys}
    hits = defaultdict(set)
    def choices(mask,w):
        for positions in combinations(bits(mask),w):
            yield sum(1<<j for j in positions)
    def digits(e,f):
        return [0 if e>>j&1 else 1 if f>>j&1 else 2 for j in range(p)]
    for size,length in ((h-1,h),(h,h-1),(h,h)):
        for e in choices(r.all,size):
            b = image[e]
            delta = e^star[b]
            if b.bit_count()!=size or not delta or not e&(delta&-delta):
                continue
            for f in choices(r.all^e,length):
                g = image[f]
                if g&b or g.bit_count()!=length:
                    continue
                t = f^star[r.all^b^g]
                if t>=t^delta:
                    continue
                k = delta,t
                need(k in counts,"missing control pattern")
                pair = digits(e,f),digits(b,g)
                row = counts[k]
                row[0] += 1
                for j in range(1,p//2+1):
                    c = Counter((x[(i+j)%p]-z)%3 for x in pair for i,z in enumerate(x))
                    if [c[i] for i in range(3)]!=[2*h-2,2*h,2*h]:
                        break
                    row[j] += 1
                else:
                    hits[k].add((e,f))
    return counts,hits


def small(binary):
    for p in (5,11):
        operators = patterns = balanced = exact = 0
        for u in range(1,1<<p):
            if not u.bit_count()%2 or any((u&((u<<j)|(u>>(p-j)))).bit_count()%2 for j in range(1,p)):
                continue
            r = Ring(p,u)
            keys = []
            for t in range(1,r.all):
                s = r.star(r.image(t))
                if t<s:
                    keys.append((t^s,t))
            runs = [parse(run(binary,r,m,keys),r,m,keys) for m in (0,1)]
            counts,hits = literal(r,keys)
            for k in keys:
                a = checked(r,k,runs[0][k],runs[1][k])
                need(a[7:-1]==counts[k] and runs[0][k][1]==hits[k],"literal word count")
                balanced += counts[k][0]
                exact += counts[k][-1]
            operators += 1
            patterns += len(keys)
        need(operators=={5:5,11:33}[p],"control operators")
        print("controls",p,operators,patterns,balanced,exact,flush=True)


def group(root,p,d,row,binary):
    r = Ring(p,row["support"])
    keys = [(h,t) for size,h,t in row["items"] if size==d and t<t^h]
    out = []
    stream = sha256()
    for index,k in enumerate(keys):
        need(not (root/"witness.txt").exists(),"pending witness")
        h,t = k
        need((h|t).bit_count()==d and h and r.star(r.image(t))==h^t,"pattern")
        records = []
        for mode in (0,1):
            path = root/f"{p}-{d}-{r.u}-{index:04d}-{mode}.txt"
            if path.exists():
                raw = path.read_text()
            else:
                need(binary,"missing checkpoint")
                try:
                    raw = run(binary,r,mode,[k])
                except subprocess.CalledProcessError as e:
                    if "pair " in e.stdout:
                        store(root/"witness.txt",f"{p} {r.u} {mode}\n"+e.stdout)
                    raise
            records.append(parse(raw,r,mode,[k])[k])
            if not path.exists():
                store(path,raw)
            stream.update(raw.encode())
        counts = checked(r,k,*records)
        out.append(counts)
        if binary and index%8==0:
            print("progress",p,d,r.u,index+1,len(keys),counts[:15],flush=True)
    need(len(list(root.glob(f"{p}-{d}-{r.u}-*.txt")))==2*len(keys),"extra case")
    print("verified",p,d,r.u,len(keys),flush=True)
    return dict(support=r.u,cases=out,sha256=stream.hexdigest())


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("work",type=Path)
    parser.add_argument("period",type=int,choices=(53,59))
    parser.add_argument("distance",type=int,choices=(9,10,11,12))
    parser.add_argument("--binary",type=Path)
    parser.add_argument("--controls",action="store_true")
    output = parser.add_mutually_exclusive_group(required=True)
    output.add_argument("--write",type=Path)
    output.add_argument("--compare",type=Path)
    args = parser.parse_args()
    root,p,d = args.work,args.period,args.distance
    binary = args.binary.resolve() if args.binary else None
    need(not args.controls or binary,"controls require an executable")
    root.mkdir(exist_ok=True,parents=True)
    with (root/"search.lock").open("a") as guard:
        fcntl.flock(guard,fcntl.LOCK_EX|fcntl.LOCK_NB)
        os.set_inheritable(guard.fileno(),True)
        need(not (root/"witness.txt").exists(),"pending witness")
        inv = json.loads((HERE/INV).read_bytes())
        need(inv["limit"]==12 and all(digest(HERE/f)==v for f,v in inv["sources"].items()),
             "inventory sources")
        need([row["support"] for row in inv[str(p)]]==I["SHORT"]["masks"](p),"support list")
        manifest = root/"manifest.json"
        settings = config()
        if binary:
            store(manifest,dump(dict(config=settings,binary=digest(binary))))
        need(json.loads(manifest.read_bytes())["config"]==settings,"work pins")
        if args.controls:
            small(binary)
        rows = [group(root,p,d,row,binary) for row in inv[str(p)]]
        cases = [case for row in rows for case in row["cases"]]
        print("total",p,d,len(cases),[sum(col) for col in zip(*(c[1:-1] for c in cases))],flush=True)
        data = dict(config=settings,period=p,distance=d,rows=rows)
        if args.write:
            store(args.write,dump(data))
        else:
            need(data==json.loads(args.compare.read_bytes()),"receipt mismatch")


if __name__=="__main__":
    main()
