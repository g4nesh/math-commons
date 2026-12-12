"""Check the translated color search in the equal-shift branch at 59."""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import fcntl
import json
import os
import subprocess

HERE = Path(__file__).resolve().parent


def need(ok,why):
    if not ok:
        raise ValueError(why)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def record(path,data):
    if path.exists():
        need(path.read_text()==data, "changed result")
        return
    tmp = path.with_suffix(f".{os.getpid()}.tmp")
    tmp.write_text(data)
    tmp.replace(path)


def dump(data):
    return json.dumps(data,indent=2,sort_keys=True)+"\n"


def config():
    return dict(schema=1,sources={f:digest(HERE/f) for f in ("translated59.cpp","translated59.py")})


class Ring:
    def __init__(self,p,sign):
        self.p,self.h,self.all = p,(p+1)//3,(1<<p)-1
        self.coeff = {(1+sign*i*i)%p for i in range(1,p)}

    def rot(self,x,d):
        return ((x<<d)|(x>>(self.p-d)))&self.all

    def image(self,x,flag,sign):
        m = self.all if flag else 0
        for j in self.coeff:
            m ^= self.rot(x,sign*j%self.p)
        return m

    def center(self,x):
        # Start just after the unique minimum of the partial sums.
        e = x.bit_count()
        minimum = pos = value = 0
        for j in range(self.p-1):
            value += self.p*(x>>j&1)-e
            if value<minimum:
                minimum,pos = value,j+1
        return pos

    def check(self,e,d,t,n,a,b):
        h,p = self.h,self.p
        need(0<e<self.all and not (e&(d|t)) and self.center(e)==0 and
             (e.bit_count(),d.bit_count(),t.bit_count())==
             (n,h-a if n==h else h,h-b if n==h else h), "normalization or sizes")
        need(d==self.image(e,a,-1) and t==self.image(e,b,1) and e==self.image(d,a,1),
             "operator images")
        def digits(first,second):
            return [0 if first>>j&1 else 1 if second>>j&1 else 2 for j in range(p)]
        x,y = digits(e,d),digits(t,e)
        # Literal digit transition tables. In the common color alignment the
        # second row is rotated by one phase, preserving these tables.
        exact = skew = True
        for j in range(1,p):
            c = Counter((z[(i+j)%p]-z[i])%3 for z in (x,y) for i in range(p))
            exact &= [c[i] for i in range(3)]==[2*h-2,2*h,2*h]
            skew &= c[1]==c[2]
        return skew,exact

    def reverse(self,triple):
        def star(mask):
            return sum(1<<(-j%self.p) for j in range(self.p) if mask>>j&1)
        e,d,t = triple
        shift = -self.center(star(e))%self.p
        return tuple(self.rot(star(x),shift) for x in (e,t,d))

    def literal(self,n,a,b):
        need(self.p==11,"literal period")
        out = set()
        for sites in combinations(range(self.p),n):
            e = sum(1<<j for j in sites)
            if self.center(e):
                continue
            d,t = self.image(e,a,-1),self.image(e,b,1)
            if not e&(d|t) and [d.bit_count(),t.bit_count()]==[
                    self.h-z if n==self.h else self.h for z in (a,b)]:
                out.add((e,d,t))
        return out


def validate(raw,key,cut):
    p,sign,n,a,b = key
    ring = Ring(p,sign)
    lines = raw.splitlines()
    tag,*nums = lines[-1].split()
    args = tuple(map(int,nums))
    need(tag=="done" and args[:6]==(*key,cut),"case summary")
    nodes,cuts,visits,no_overlap,correct,balanced,skew,pairs = args[6:]
    need(nodes>=cuts>=0 and cuts<=visits<=cuts<<cut and
         visits>=no_overlap>=correct>=balanced>=skew>=pairs>=0, "counts")
    seen,witnesses = set(),set()
    count = 0
    for line in lines[:-1]:
        kind,*values = line.split()
        xyz = tuple(map(int,values))
        if kind=="pair":
            need(xyz in seen and xyz not in witnesses, "pair record")
            witnesses.add(xyz)
            continue
        need(kind=="triple" and xyz not in seen, "repeated solution")
        s,v = ring.check(*xyz,n,a,b)
        count += s
        need(v==("pair "+" ".join(values) in lines), "exact pair check")
        seen.add(xyz)
    need((len(seen),count,len(witnesses))==(balanced,skew,pairs),"terminal counts")
    if p==11:
        need(seen==ring.literal(n,a,b), "powerset")
    else:
        need(not pairs,"witness")
    return dict(cutoff=cut,nodes=nodes,leaves=cuts,scanned=visits,disjoint=no_overlap,
                sizes=correct,sha256=sha256(raw.encode()).hexdigest()),seen,skew,pairs


def groups(p):
    h = (p+1)//3
    for sign in (1,-1):
        yield (p,sign,h-1,1,1)
        for a in range(2):
            for b in range(2):
                yield (p,sign,h,a,b)


def one(work,binary,key):
    period,sign,n,a,b = key
    results = []
    first = None
    for cut in ((2,6) if period==11 else (7,9)):
        path = work/("-".join(map(str,(*key,cut)))+".txt")
        if path.exists():
            raw = path.read_text()
        else:
            need(binary and not (work/"witness.txt").exists(),"missing batch or witness pending")
            try:
                raw = subprocess.check_output([binary,*map(str,(*key,cut))],text=True,close_fds=False)
            except subprocess.CalledProcessError as exc:
                if "pair " in exc.stdout:
                    record(work/"witness.txt",str(key)+"\n"+exc.stdout)
                raise
        info,seen,skew,pairs = validate(raw,key,cut)
        if first is None:
            first = seen
        need(seen==first,"cutoffs disagree")
        record(path,raw)
        results.append(info)
    if period==59:
        print("verified",*key,len(first),skew,pairs,flush=True)
    return dict(key=list(key),cuts=results,balanced=len(first),skew=skew,pairs=pairs,
                triples_sha256=sha256(dump(sorted(first)).encode()).hexdigest()),first


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("work",type=Path)
    parser.add_argument("--binary",type=Path)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--write",type=Path)
    mode.add_argument("--compare",type=Path)
    args = parser.parse_args()
    work = args.work
    work.mkdir(parents=True,exist_ok=True)
    binary = args.binary.resolve() if args.binary else None
    data = dict(config=config(),rows=[])
    with (work/"guard").open("a") as guard:
        fcntl.flock(guard,fcntl.LOCK_EX|fcntl.LOCK_NB)
        os.set_inheritable(guard.fileno(),True)
        need(not (work/"witness.txt").exists(),"review witness")
        manifest = work/"manifest.json"
        if binary:
            record(manifest,dump(dict(config=config(),binary=digest(binary))))
        need(json.loads(manifest.read_bytes())["config"]==config(),"changed search")
        for p in (11,59):
            lookup = {}
            for key in groups(p):
                row,seen = one(work,binary,key)
                data["rows"].append(row)
                lookup[key] = seen
            for key,seen in lookup.items():
                _,sign,n,a,b = key
                r = Ring(p,sign)
                need({r.reverse(w) for w in seen}==lookup[p,sign,n,b,a],"swap and reverse")
            print("checked",p,sum(map(len,lookup.values())),flush=True)
        if args.write:
            record(args.write,dump(data))
        else:
            need(json.loads(args.compare.read_bytes())==data,"mismatched receipt")


if __name__=="__main__":
    main()
