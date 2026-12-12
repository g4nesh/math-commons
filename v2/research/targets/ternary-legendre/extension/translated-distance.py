"""Join short translated differences at weight 13 and check candidate words and lags."""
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
I = runpy.run_path(str(HERE/"close13-inventory.py"))
T,Ring,bits = I["TRANS"],I["Ring"],I["bits"]
need,digest,dump,store = [I["SHORT"][f] for f in ("need","digest","dump","store")]
FILES = ("translated-distance.cpp","translated-distance.py","translate13.py","close13-inventory.py")


def config():
    return dict(schema=1,width=6,extra=5,sources={**I["SHORT"]["sources"](),
                **{f:digest(HERE/f) for f in FILES}})


def job(binary,r,m,w):
    return subprocess.check_output([binary,str(r.p),str(r.u),str(m),str(w),"5"],
                                   text=True,close_fds=False)


def direct(r,w):
    # Literal oracle on small rings. Try every marked mask, then all subsets
    # of D and each permitted number of additional switched sites.
    totals = [[0]*6 for _ in range(6)]
    selected = [0,0]
    answers = set()
    m = I["inverse"](r,r.u)
    table = [0]*(r.all+1)
    for a in range(r.all+1):
        z = 0
        for j in bits(a):
            z ^= r.rot(m,j)
        table[a] = z
    for e in range(r.all+1):
        k = e.bit_count()
        if k not in (r.h-1,r.h):
            continue
        b = r.image(e)
        d = b^e
        if b.bit_count()!=k or d.bit_count()!=w or sum(bits(d))%r.p:
            continue
        selected[int(k==r.h)] += 1
        for n in range(w//2,6):
            for sites in combinations(bits(r.all^(e|b)),n):
                z = sum(1<<j for j in sites)
                row = totals[n]
                before = row[1]
                for t in I["SHORT"]["M"]["subsets"](d):
                    f = table[t|z]^(r.all if k==r.h else 0)
                    g = f^t^z
                    if f&e or g&b:
                        continue
                    row[1] += 1
                    if (t|z).bit_count()%2 or min((t|z).bit_count(),(d^t^z).bit_count())<w:
                        continue
                    row[2] += 1
                    if f.bit_count()!=2*r.h-1-k or g.bit_count()!=f.bit_count():
                        continue
                    need(r.image(f)==g,"direct image")
                    answers.add((d,e,f,t,z))
                    row[3] += 1
                    x,y = digits(r.p,e,f),digits(r.p,b,g)
                    stats = [Counter((s[(i+j)%r.p]-c)%3 for s in (x,y) for i,c in enumerate(s))
                             for j in range(1,r.p)]
                    if all(c[1]==c[2] for c in stats):
                        row[4] += 1
                        row[5] += all(c[0]==2*r.h-2 for c in stats)
                row[0] += before!=row[1]
    return selected,totals[w//2:],answers


def digits(p,e,f):
    return [0 if e>>j&1 else 1 if f>>j&1 else 2 for j in range(p)]


def check_final(r,e,b,f,g):
    # Literal lag counts on all words passing skew. A reflected match, if
    # present, has its center fixed by the two first moments of E and B.
    point = ((sum(bits(e))+sum(bits(b)))*pow(e.bit_count(),-1,r.p))%r.p
    reflected = (r.rot(r.star(e),point)==b and r.rot(r.star(f),point)==g)
    x,y = digits(r.p,e,f),digits(r.p,b,g)
    for j in range(1,r.p):
        c = [0]*3
        for s in (x,y):
            for i,t in enumerate(s):
                c[(s[(i+j)%r.p]-t)%3] += 1
        need(c[1]==c[2],"skew")
        if c[0]!=2*r.h-2:
            return reflected,j
    return reflected,0


def read(r,m,w,raw):
    *lines,last = raw.splitlines()
    label,*values = last.split()
    p,v,s,k,bound,n,small,large,*fields = map(int,values)
    need(label=="done" and (p,v,s,k,bound)==(r.p,r.u,m,w,5) and n*p==comb(p,w) and
         n>=small+large and min(small,large)>=0,"case header")
    rows = [fields[i:i+6] for i in range(0,len(fields),6)]
    need(len(rows)==6-w//2 and len(fields)==6*len(rows),"length")
    for row in rows:
        need(0<=row[0]<=row[1]<=row[0]*(1<<w) and row[1:]==sorted(row[1:],reverse=True)
             and row[-1]>=0,"counter order")
    covered = [[0]*3 for _ in rows]
    saved = set()
    hits = set()
    finalists = []
    failures = Counter()
    cols = [r.rot(m,j) for j in range(p)]
    for line in lines:
        parts = line.split()
        d,e,f,t,z = entry = tuple(map(int,parts[1:]))
        if parts[0]=="pair":
            need(p<=11 and entry not in hits,"witness requires review")
            hits.add(entry)
            continue
        need(parts[0]=="word" and entry not in saved,"unknown or duplicate entry")
        saved.add(entry)
        b,g = e^d,f^t^z
        a = e.bit_count()
        extra = z.bit_count()
        need(0<d<=r.all and 0<e<=r.all and 0<f<=r.all and 0<=z<=r.all and
             d.bit_count()==w and not t&~d and not (e|b)&z and w//2<=extra<=5 and
             min((t|z).bit_count(),(d^t^z).bit_count())>=w,"difference sets")
        need(not(e&f or b&g) and a in (r.h-1,r.h) and b.bit_count()==a and
             f.bit_count()==g.bit_count()==2*r.h-1-a,"partitions")
        # Recover both flags by applying the verified inverse to the two differences.
        u = r.all if a==r.h-1 else 0
        origin = 0
        for i in bits(d):
            origin += i
            u ^= cols[i]
        y = r.all if a==r.h else 0
        for i in bits(t|z):
            y ^= cols[i]
        need(origin%p==0 and (u,y)==(e,f),"center or inverse images")
        ct = covered[extra-w//2]
        ct[0] += 1
        for j in range(1,p//2+1):
            if ((r.rot(e,j)&f).bit_count()+(r.rot(b,j)&g).bit_count()!=
                (r.rot(f,j)&e).bit_count()+(r.rot(g,j)&b).bit_count()):
                break
        else:
            ct[1] += 1
            reflected,lag = check_final(r,e,b,f,g)
            ct[2] += not lag
            failures[lag] += 1
            finalists.append((entry,reflected))
    need(covered==[c[3:] for c in rows] and len(hits)==failures[0],"lag coverage")
    return [small,large],rows,saved,finalists


def controls(binary):
    total = Counter()
    for u in range(2,1<<11):
        if not u.bit_count()%2 or any((u&((u<<j)|(u>>(11-j)))).bit_count()%2 for j in range(1,11)):
            continue
        r = Ring(11,u)
        m = I["inverse"](r,u)
        for w in (2,4,6):
            result = read(r,m,w,job(binary,r,m,w))
            need(result[:3]==direct(r,w),"literal completion")
            total.update(cases=1,balanced=len(result[2]),skew=len(result[3]),
                         pairs=sum(row[-1] for row in result[1]))
    need(total["cases"]==96,"control operators")
    print("controls",dict(total),flush=True)


def group(root,p,u,binary,inventory):
    r = Ring(p,u)
    cases = []
    finals = []
    stream = sha256()
    for v,shifts in T["plan"](p,u):
        q = shifts[0]
        need(not (root/"witness.txt").exists(),"pending witness")
        file = root/f"{p}-{u}-{q:02d}.txt"
        m = I["inverse"](r,v)
        if file.exists():
            raw = file.read_text()
        else:
            need(binary,"missing checkpoint")
            try:
                raw = job(binary,Ring(p,v),m,6)
            except subprocess.CalledProcessError as e:
                if "pair " in e.stdout:
                    store(root/"witness.txt",f"{p} {v}\n"+e.stdout)
                raise
        sizes,rows,words,exact = read(Ring(p,v),m,6,raw)
        need(not any(row[-1] for row in rows),"positive case requires review")
        if inventory:
            _,marked = I["recover"](r,v,inventory)
            need(sizes==[sum(e.bit_count()==k for d,e in marked) for k in (r.h-1,r.h)],
                 "input inventory")
        if not file.exists():
            store(file,raw)
        stream.update(raw.encode())
        finals.extend([q,*item] for item,flag in exact)
        cases.append([q,len(shifts),m,*sizes,*rows,sum(flag for item,flag in exact)])
        if binary and q%10==0:
            print("shift",p,u,q,sizes,len(words),len(exact),cases[-1][-1],flush=True)
    need(len(list(root.glob(f"{p}-{u}-*.txt")))==len(cases),"extra task")
    total = [[sum(col) for col in zip(*(row[j] for row in cases))] for j in (5,6,7)]
    print("verified",p,u,len(cases),len(finals),sum(row[-1] for row in cases),total,flush=True)
    return dict(support=u,cases=cases,totals=total,sha256=stream.hexdigest()),finals


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("work",type=Path)
    parser.add_argument("period",type=int,choices=(53,59))
    parser.add_argument("--binary",type=Path)
    parser.add_argument("--archive",type=Path,required=True)
    parser.add_argument("--controls",action="store_true")
    parser.add_argument("--inventory",action="store_true")
    output = parser.add_mutually_exclusive_group(required=True)
    output.add_argument("--write",type=Path)
    output.add_argument("--compare",type=Path)
    args = parser.parse_args()
    p,root = args.period,args.work
    binary = args.binary.resolve() if args.binary else None
    need(not args.controls or binary,"controls require an executable")
    root.mkdir(exist_ok=True,parents=True)
    with (root/"search.lock").open("a") as guard:
        fcntl.flock(guard,fcntl.LOCK_EX|fcntl.LOCK_NB)
        os.set_inheritable(guard.fileno(),True)
        need(not (root/"witness.txt").exists(),"pending witness")
        pins = config()
        manifest = root/"manifest.json"
        if binary:
            store(manifest,dump(dict(config=pins,binary=digest(binary))))
        need(json.loads(manifest.read_bytes())["config"]==pins,"work pins")
        if args.controls:
            controls(binary)
        inventory = I["centered"](p,6) if args.inventory else None
        rows,finals = zip(*(group(root,p,u,binary,inventory) for u in I["SHORT"]["masks"](p)))
        raw = (json.dumps(finals,separators=(",",":"))+"\n").encode()
        if args.write and not args.archive.exists():
            with args.archive.open("xb") as f:
                f.write(gzip.compress(raw,mtime=0))
        need(gzip.decompress(args.archive.read_bytes())==raw,"archive mismatch")
        data = dict(config=pins,period=p,rows=list(rows),finalists_sha256=sha256(raw).hexdigest())
        if args.write:
            store(args.write,dump(data))
        else:
            need(data==json.loads(args.compare.read_bytes()),"receipt mismatch")


if __name__=="__main__":
    main()
