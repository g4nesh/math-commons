"""Replay the fixed-color search with a quadratic skew residual at 53 and 59."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from hashlib import sha256
from pathlib import Path
import fcntl
import json
import os
import runpy
import subprocess

HERE = Path(__file__).resolve().parent
SHORT = runpy.run_path(str(HERE/"mirror-blocks-run.py"))
M = SHORT["M"]
need, store, dump, digest = (SHORT[k] for k in ("need","store","dump","digest"))
NAMES = ("mirror-colors.cpp","mirror-colors.py","mirror-blocks-53.json","mirror-blocks-59.json")
STEP = 1<<20


def sources():
    return {**SHORT["sources"](), **{k:digest(HERE/k) for k in NAMES}}


def inventory(p):
    data = json.loads((HERE/f"mirror-blocks-{p}.json").read_bytes())
    need(data["period"]==p and data["config"]==dict(limit=12,schema=1,sources=SHORT["sources"]()),
         "wrong short search")
    need([row["support"] for row in data["rows"]]==SHORT["masks"](p), "support census")
    return data["rows"]


def keys(seq):
    return tuple(int(x) for x in seq)


def dimensions(p,e,a,b,d):
    # The shortened kernel contains the complement of E. When that
    # complement is even it belongs to the dual, forcing b=a.
    base = p-e-p//2
    return (base+int(e%2==0)<=a<=p//2+1 and b==a-int(e%2==0)
            and b-(a-base)<=d<=b)


def sorted_rows(data):
    return [[*k,*v] for k,v in sorted(data.items())]


class Audit:
    def __init__(self,p,u):
        self.ring = M["Ring"](p,u)
        self.p = p
        self.u = u
        # Recover a mask's index from the same independent columns, with low pivots.
        self.pivots = {}
        for v in reversed(self.ring.k):
            x = 1<<len(self.pivots)
            while v:
                t = v & -v
                if t not in self.pivots:
                    self.pivots[t] = v,x
                    break
                a,b = self.pivots[t]
                v ^= a
                x ^= b
        need(len(self.pivots)==p//2,"even rank")

    def index(self,v):
        if v.bit_count()%2:
            v ^= self.ring.all
        gray = 0
        while v:
            a,b = self.pivots[v&-v]
            v ^= a
            gray ^= b
        out = 0
        while gray:
            out ^= gray
            gray >>= 1
        return out

    def parse(self,raw,start,stop):
        p,ring = self.p,self.ring
        counts, dims, tested = {}, Counter(), defaultdict(lambda:[0]*7)
        fillings = set()
        dist = None
        for line in raw.splitlines():
            need(dist is None,"data after range")
            tag,*values = line.split()
            data = keys(values)
            if tag=="range":
                need(data[:4]==(p,self.u,start,stop),"wrong range")
                dist = list(data[4:])
            elif tag=="dim":
                e,a,b,d,n = data
                need(e in (ring.h-1,ring.h) and dimensions(p,e,a,b,d) and
                     n>0 and not dims[e,a,b,d], "dimension")
                dims[e,a,b,d] = n
            elif tag=="count":
                e,c,*v = data
                need(e in (ring.h-1,ring.h) and 0<c<p-e and c%2==0 and (e,c) not in counts,
                     "block sizes")
                x,y,z,lift,balanced,exact,pairs = v
                need(x>=y>=z>=0 and x>0 and lift>=4*z and lift%4==0 and
                     lift>=balanced>=exact>=pairs==0 and balanced%2==exact%2==0, "counters")
                counts[e,c] = v
            else:
                need(tag=="lift","unexpected record")
                e,c,f = data
                need(0<e<=ring.all and 0<c<=ring.all and 0<=f<=ring.all and not c&e and
                     c!=ring.all^e and c.bit_count()%2==0 and
                     e.bit_count() in (ring.h-1,ring.h) and ring.fixed(e) and ring.fixed(c),
                     "lift masks")
                need(start<=self.index(e)<stop and data not in fillings, "lift index")
                fillings.add(data)
                ring.fill(tested[e.bit_count(),c.bit_count()],e,f,c)
        need(dist and len(dist)==p+1 and min(dist)>=0 and dist==dist[::-1] and
             sum(dist)==2*(stop-start) and dist[0]==int(start==0),"fixed color histogram")
        for size,group in Counter((e,c) for e,c,_ in fillings).items():
            need(group>=4 and not group&(group-1),"affine fiber")
            tested[size[0].bit_count(),size[1].bit_count()][2] += 1
        need(tested.keys()<=counts.keys() and
             all(v[2:]==tested[k][2:] for k,v in counts.items()), "lift recount")
        for e in (ring.h-1,ring.h):
            sub = [(b,d,n) for (k,a,b,d),n in dims.items() if k==e]
            need(sum(n for b,d,n in sub)==dist[e], "color counts")
            # C=0 is omitted, and C=E^c is forbidden if it is even.
            full = int((p-e)%2==0)
            pairs = [v for (k,c),v in counts.items() if k==e]
            need(sum(v[0] for v in pairs)==sum(n*((1<<b)-1-full) for b,d,n in sub),
                 "number of disjoint fixed blocks")
            loss = sum(n*((1<<d)-1) for b,d,n in sub)-sum(v[1] for v in pairs)
            need(0<=loss<=dist[e]*full, "reachable blocks")
        return dist,dims,counts,fillings

    def literal(self):
        ring = self.ring
        need(ring.p<=11, "small controls")
        fixed = {e for e in range(ring.all+1) if ring.fixed(e)}
        dist = [0]*(ring.p+1)
        dims,counts,fillings = Counter(),defaultdict(lambda:[0]*7),set()
        for e in fixed:
            dist[e.bit_count()] += 1
            if e.bit_count() not in (ring.h-1,ring.h):
                continue
            other = ring.all ^ e
            free = {c for c in fixed if not e&c}
            even = {c for c in free if not c.bit_count()%2}
            by_c = defaultdict(list)
            for f in M["subsets"](other):
                by_c[f^ring.star(ring.image(f))].append(f)
            image = even & by_c.keys()
            abc = tuple(len(x).bit_length()-1 for x in (free,even,image))
            dims[(e.bit_count(),*abc)] += 1
            for c in even-{0,other}:
                v = counts[e.bit_count(),c.bit_count()]
                v[0] += 1
                v[1] += int(c in by_c)
                good = False
                for f in by_c[c]:
                    if any(x%4 for x in ring.skew(e,c,f&c)):
                        continue
                    good = True
                    fillings.add((e,c,f))
                    ring.fill(v,e,f,c)
                v[2] += int(good)
        return dist,dims,counts,fillings


def command(binary,p,u,start,stop):
    return subprocess.check_output([binary,*map(str,(p,u,start,stop))], text=True, close_fds=False)


def controls(binary):
    for p in (5,11):
        units = blocks = lifts = 0
        for u in range(1,1<<p):
            if any((u & (((u<<j)|(u>>(p-j))) & ((1<<p)-1))).bit_count()%2!=int(j==0)
                   for j in range(p)):
                continue
            audit = Audit(p,u)
            stop = 1<<(p//2)
            raw = command(binary,p,u,0,stop)
            actual = audit.parse(raw,0,stop)
            need(actual==audit.literal(),f"small ring {p} {u}")
            units += 1
            blocks += sum(v[0] for v in actual[2].values())
            lifts += len(actual[3])
        need(units=={5:5,11:33}[p], "control operators")
        print("literal",p,units,"operators",blocks,"triples",lifts,"lifts",flush=True)


def old_lifts(work,p,row):
    folder = work/f"{p}-{row['support']}"
    stream = sha256()
    result = set()
    need(digest(folder/"inventory.txt")==row["inventory_sha256"], "short inventory digest")
    for path in sorted(folder.glob("batch-*.txt")):
        raw = path.read_bytes()
        stream.update(raw)
        for line in raw.decode().splitlines():
            if not line.startswith("lift "):
                continue
            _,t,tag,e,f = line.split()
            t,e,f = map(int,(t,e,f))
            c = t if tag=="C" else ((1<<p)-1)^e^t
            item = (e,c,f)
            need(tag in ("C","S") and item not in result, "short lift list")
            result.add(item)
    need(stream.hexdigest()==row["cases_sha256"], "short batch digest")
    return result


def short_check(p,row,counts):
    for w in range(1,13):
        for role in ("C","S"):
            total = [0]*7
            for (e,c),v in counts.items():
                if (c if role=="C" else p-e-c)==w:
                    total = [x+y for x,y in zip(total,v)]
            expected = row["by_weight"].get(str(w),{}).get(role,[0]*7)
            need(total[:1]+total[3:]==expected[:1]+expected[3:],f"short totals {p} {w} {role}")


def validate(p,row,summary):
    need(row["support"]==summary["support"] and summary["weights"]==row["weights"],
         "distribution replay")
    dims,counts = summary["dimensions"],summary["counts"]
    groups = {(e,c):v for e,c,*v in counts}
    need(len(groups)==len(counts) and counts==sorted(counts) and dims==sorted(dims),
         "duplicate or unordered result")
    h = (p+1)//3
    for e,a,b,d,n in dims:
        need(e in (h,h-1) and dimensions(p,e,a,b,d) and n>0,
             "dimension range")
    for (e,c),v in groups.items():
        x,y,z,l,bal,exact,pairs = v
        need(e in (h,h-1) and 0<c<p-e and c%2==0 and x>=y>=z>=0 and x>0 and
             l>=4*z and l%4==0 and l>=bal>=exact>=pairs==0 and bal%2==exact%2==0, "sizes")
    for e in (h,h-1):
        sub = [(b,d,n) for size,a,b,d,n in dims if size==e]
        full = int((p-e)%2==0)
        v = [item for (k,c),item in groups.items() if k==e]
        need(sum(n for _,_,n in sub)==row["weights"][e], "fixed color count")
        need(sum(t[0] for t in v)==sum(n*((1<<b)-1-full) for b,d,n in sub),
             "total eligible triples")
        gap = sum(n*((1<<d)-1) for b,d,n in sub)-sum(t[1] for t in v)
        need(0<=gap<=row["weights"][e]*full, "total reachable triples")
    short_check(p,row,groups)
    expected = sum(v[3] for (e,c),v in groups.items() if min(c,p-e-c)<=12)
    need(summary["short_lifts"]==expected,"number of short lifts")
    for name in ("batches_sha256","short_sha256"):
        s = summary[name]
        need(len(s)==64 and s==bytes.fromhex(s).hex(), "digest syntax")
    return [sum(col) for col in zip(*groups.values())]


def group(work,p,row,binary,short_work):
    u = row["support"]
    folder = work/f"{p}-{u}"
    folder.mkdir(exist_ok=True)
    audit = Audit(p,u)
    dist = [0]*(p+1)
    dims = Counter()
    counts = defaultdict(lambda:[0]*7)
    stream = sha256()
    short = set()
    size = 1<<(p//2)
    for start in range(0,size,STEP):
        need(not (work/"witness.txt").exists(),"witness pending")
        stop = start+STEP
        path = folder/f"{start:09d}.txt"
        if path.exists():
            raw = path.read_text()
        else:
            need(binary,"missing batch")
            try:
                raw = command(binary,p,u,start,stop)
            except subprocess.CalledProcessError as exc:
                if "pair " in exc.stdout:
                    store(work/"witness.txt",f"{p} {u} {start} {stop}\n"+exc.stdout)
                raise
        weights,profile,parts,lifts = audit.parse(raw,start,stop)
        stream.update(raw.encode())
        dist = [x+y for x,y in zip(dist,weights)]
        dims.update(profile)
        for k,v in parts.items():
            counts[k] = [x+y for x,y in zip(counts[k],v)]
        for e,c,f in lifts:
            if min(c.bit_count(),p-e.bit_count()-c.bit_count())<=12:
                short.add((e,c,f))
        if not path.exists():
            store(path,raw)
            if (stop//STEP)%8==0 or start==0:
                print("range",p,u,stop//STEP,size//STEP,dist[(p+1)//3-1:(p+1)//3+1],
                      sum(row[3] for row in counts.values()),flush=True)
    need(len(list(folder.glob("*.txt")))==size//STEP,"extra batches")
    if short_work:
        need(old_lifts(short_work,p,row)==short,"short lifts differ")
    result = dict(support=u,weights=dist,dimensions=[[*k,v] for k,v in sorted(dims.items())],
                  counts=sorted_rows(counts),batches_sha256=stream.hexdigest(),
                  short_lifts=len(short),short_sha256=sha256(dump(sorted(short)).encode()).hexdigest())
    print("verified",p,u,*validate(p,row,result),flush=True)
    return result


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    parser.add_argument("period",type=int,choices=(53,59))
    parser.add_argument("--supports",type=int,nargs="+")
    parser.add_argument("--binary",type=Path)
    parser.add_argument("--short-work", type=Path)
    out = parser.add_mutually_exclusive_group(required=True)
    out.add_argument("--write", type=Path)
    out.add_argument("--compare", type=Path)
    args = parser.parse_args()
    p = args.period
    rows = inventory(p)
    if args.supports:
        rows = [row for row in rows if row["support"] in args.supports]
        need([row["support"] for row in rows]==args.supports, "unsupported quotient list")
    work = args.work
    work.mkdir(exist_ok=True,parents=True)
    binary = args.binary.resolve() if args.binary else None
    config = dict(schema=1,step=STEP,sources=sources())
    with (work/"guard").open("a") as guard:
        fcntl.flock(guard,fcntl.LOCK_EX|fcntl.LOCK_NB)
        os.set_inheritable(guard.fileno(),True)
        need(not (work/"witness.txt").exists(), "witness pending")
        path = work/"manifest.json"
        if binary:
            controls(binary)
            store(path,dump(dict(config=config,binary=digest(binary))))
        need(json.loads(path.read_bytes())["config"]==config,"changed search")
        data = dict(config=config,period=p,rows=[group(work,p,row,binary,args.short_work)
                                               for row in rows])
        if args.write:
            store(args.write,dump(data))
        else:
            need(json.loads(args.compare.read_bytes())==data, "full receipt mismatch")


if __name__ == "__main__":
    main()
