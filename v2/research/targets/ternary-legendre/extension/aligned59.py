"""Check both principal phases of the reflected residue-mask search."""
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
INV = runpy.run_path(str(HERE/"aligned59-inventory.py"))
need, digest, positions = (INV[k] for k in ("need","digest","positions"))
STEP = 1024


def config():
    files = ["aligned59-inventory.cpp","aligned59-inventory.py","aligned59-inventory.json",
             "aligned59.cpp","aligned59.py"]
    return dict(schema=1,chunk=STEP,sources={k:digest(HERE/k) for k in files})


def store(path,text):
    if path.exists():
        need(path.read_text()==text,"changed output")
        return
    tmp = path.with_suffix(f".{os.getpid()}.tmp")
    tmp.write_text(text)
    tmp.replace(path)


def dump(data):
    return json.dumps(data,sort_keys=True,indent=2)+"\n"


def subset(m):
    y = m
    while True:
        yield y
        if not y:
            break
        y = (y-1)&m


def span(cols):
    pivots = {}
    for v in cols:
        while v:
            i = v.bit_length()
            if i not in pivots:
                pivots[i] = v
                break
            v ^= pivots[i]
    return pivots


def contains(pivots,v):
    while v:
        i = v.bit_length()
        if i not in pivots:
            return False
        v ^= pivots[i]
    return True


class Check:
    def __init__(self,p):
        self.p, self.h, self.all = p,(p+1)//3,(1<<p)-1
        u = sum(1<<i for i in {j*j%p for j in range(1,p)})
        self.rotated = [self.rot(u,j) for j in range(p)]
        self.k = [self.star(v)^1<<j for j,v in enumerate(self.rotated)]
        self.operators = INV["tables"](self.rotated)
        self.reverse = INV["tables"]([1<<(-j%p) for j in range(p)])

    def rot(self,x,j):
        return (x<<j&self.all) | (x>>(self.p-j))

    def star(self,x):
        return sum(1<<(-i%self.p) for i in positions(x))

    def image(self,f,t):
        return INV["apply"](self.operators,f) ^ (self.all if t else 0)

    def profile(self,e):
        other = self.all^e
        b = INV["apply"](self.reverse,e)
        sites = list(positions(other))
        pivots = span(self.k[j] for j in sites)
        out = span(self.rotated[j]&b for j in sites)
        a = len(sites)-len(pivots)
        d0 = len(pivots)-len(out)
        dense = int(e.bit_count()==self.h and contains(out,b))
        # Skip C=0, then omit C=E^c in whichever parity could reach it.
        counts = [(1<<d0)-1,dense<<d0]
        t = other.bit_count()%2
        if contains(pivots,other^(self.all if t else 0)):
            counts[t] -= 1
        return a,d0+dense,counts

    def residual(self,e,c,f):
        w = self.p
        for j in range(1,w//2+1):
            x,y = self.rot(e,j),self.rot(e,w-j)
            yield (2*((x&c&f).bit_count()-(y&c&f).bit_count())
                   -(x&c).bit_count()+(y&c).bit_count())

    def inspect(self,e,c,f,counts):
        t = c.bit_count()%2
        b,g = self.star(e),self.image(f,t)
        need(0<=f<=self.all and 0<c<self.all and not (e&f or b&g or c&e)
             and c!=self.all^e and (f^self.star(g))==c and (not t or e.bit_count()==self.h),
             "lift equations")
        skew = list(self.residual(e,c,f))
        need(all(not x%4 for x in skew),"skew modulo four")
        counts[2] += 1
        if f.bit_count()!=2*self.h-1-e.bit_count() or g.bit_count()!=f.bit_count()+t:
            return
        counts[3] += 1
        if any(skew):
            return
        counts[4] += 1
        def word(a,m):
            return [0 if a>>j&1 else 1 if m>>j&1 else 2 for j in range(self.p)]
        xy = word(e,f),word(b,g)
        for d in range(1,self.p):
            n = Counter((x[(i+d)%self.p]-x[i])%3 for x in xy for i in range(self.p))
            if [n[j] for j in range(3)]!=[2*self.h-2,2*self.h,2*self.h]:
                return
        counts[5] += 1
        raise ValueError(f"literal pair {xy}")

    def literal(self,e):
        need(self.p==11,"literal size")
        b,other = self.star(e),self.all^e
        counts, found = [[0]*6,[0]*6],set()
        for t in range(1+int(e.bit_count()==self.h)):
            projected = set()
            solved = set()
            for f in subset(other):
                g = self.image(f,t)
                if g&b:
                    continue
                c = f^self.star(g)
                if not c or c==other:
                    continue
                projected.add(c)
                if all(not v%4 for v in self.residual(e,c,f)):
                    found.add((c,f))
                    self.inspect(e,c,f,counts[t])
                    solved.add(c)
            counts[t][:2] = len(projected),len(solved)
        return counts,found

    def batch(self,raw,expected):
        done = []
        found = set()
        counts = [[0]*6,[0]*6]
        for line in raw.splitlines():
            tag,*data = line.split()
            e,*info = map(int,data)
            need(len(done)<len(expected) and e==expected[len(done)],"color order")
            if tag=="lift":
                c,f = info
                need((c,f) not in found, "duplicate lift")
                found.add((c,f))
                self.inspect(e,c,f,counts[c.bit_count()%2])
            else:
                need(tag=="done" and len(info)==14, "summary format")
                a,d,reach = self.profile(e)
                need(info[:2]==[a,d], "rank dimensions")
                for c,count in Counter(c for c,f in found).items():
                    need(count>=4 and count&(count-1)==0,"fiber size")
                    counts[c.bit_count()%2][1] += 1
                for t in (0,1):
                    counts[t][0] = reach[t]
                    need(counts[t]==info[2+6*t:8+6*t], "case counts")
                if self.p==11:
                    need((counts,found)==self.literal(e),"subset comparison")
                done.append((e,a,d,counts,found))
                counts = [[0]*6,[0]*6]
                found = set()
        need(len(done)==len(expected) and not found, "truncated cases")
        return done


def actual(binary,p,masks):
    return subprocess.check_output([binary,str(p)],text=True,close_fds=False,
                                   input="".join(f"{e}\n" for e in masks))


def run(work,p,inventory,expected,binary):
    row,masks = INV["inventory"](inventory,p)
    need(expected==row,"changed inventory")
    checker = Check(p)
    folder = work/str(p)
    folder.mkdir(exist_ok=True)
    stream = sha256()
    dims = Counter()
    total = defaultdict(lambda:[0]*6)
    samples = {}
    for start in range(0,len(masks),STEP):
        need(not (work/"witness.txt").exists(), "witness pending")
        block = masks[start:start+STEP]
        path = folder/f"{start:06d}.txt"
        if path.exists():
            raw = path.read_text()
        else:
            need(binary, "missing cases")
            try:
                raw = actual(binary,p,block)
            except subprocess.CalledProcessError as exc:
                if "pair " in exc.stdout:
                    store(work/"witness.txt",f"{p} {start}\n"+exc.stdout)
                raise
        items = checker.batch(raw,block)
        for e,a,d,counts,lifts in items:
            n = e.bit_count()
            dims[n,a,d] += 1
            for t,v in enumerate(counts):
                if t and n!=checker.h:
                    need(not any(v),"deficient common color in dense mode")
                    continue
                total[n,t] = [i+j for i,j in zip(total[n,t],v)]
                if v[2] and (n,t) not in samples:
                    samples[n,t] = dict(e=e,counts=v,
                        lifts=sorted([c,f] for c,f in lifts if c.bit_count()%2==t))
        stream.update(raw.encode())
        if not path.exists():
            store(path,raw)
            if start%(32*STEP)==0:
                print("progress",p,start+len(block),len(masks),dict(total),flush=True)
    need(len(list(folder.glob("*.txt")))==(len(masks)+STEP-1)//STEP,"extra cases")
    print("verified",p,len(masks),dict(total),flush=True)
    return dict(period=p,sha256=stream.hexdigest(),colors=len(masks),
                dimensions=[[*k,v] for k,v in sorted(dims.items())],
                totals=[[*k,*v] for k,v in sorted(total.items())],
                samples=[dict(v,dense=k[1]) for k,v in sorted(samples.items())])


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("work",type=Path)
    parser.add_argument("small",type=Path)
    parser.add_argument("target",type=Path)
    parser.add_argument("--binary",type=Path)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--write",type=Path)
    mode.add_argument("--compare",type=Path)
    args = parser.parse_args()
    work = args.work
    work.mkdir(exist_ok=True,parents=True)
    binary = args.binary.resolve() if args.binary else None
    header = config()
    data = json.loads((HERE/"aligned59-inventory.json").read_bytes())
    need(data["schema"]==1 and all(digest(HERE/name)==value for name,value in data["sources"].items()),
         "inventory sources")
    with (work/"guard").open("a") as guard:
        fcntl.flock(guard,fcntl.LOCK_EX|fcntl.LOCK_NB)
        os.set_inheritable(guard.fileno(),True)
        path = work/"manifest.json"
        if binary:
            store(path,dump(dict(config=header,binary=digest(binary))))
        need(json.loads(path.read_bytes())["config"]==header,"changed run")
        records = [run(work,p,inventory,data["rows"][i],binary)
                   for i,(p,inventory) in enumerate([(11,args.small),(59,args.target)])]
        result = dict(config=header,rows=records)
        if args.write:
            store(args.write,dump(result))
        else:
            need(result==json.loads(args.compare.read_bytes()),"final report")


if __name__=="__main__":
    main()
