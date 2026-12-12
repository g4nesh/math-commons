"""Verify affine matches on the two multiplicative cycles at periods 11 and 59."""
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


def need(ok,message):
    if not ok:
        raise ValueError(message)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def store(path,text):
    if path.exists():
        need(path.read_text()==text, "existing output changed")
        return
    temp = path.with_suffix(f".{os.getpid()}.tmp")
    temp.write_text(text)
    temp.replace(path)


def dump(data):
    return json.dumps(data,sort_keys=True,indent=2)+"\n"


def config():
    return dict(schema=1,sources={f:digest(HERE/f) for f in ("multiplier59.cpp","multiplier59.py")})


def reps(p):
    return [s for s in range(2,p-1) if s<pow(s,-1,p)]


def square(p,s):
    return pow(s,p//2,p)==1


def flags(p,s):
    h = (p+1)//3
    yield (h-1,1,1)
    yield (h,0,0)
    if square(p,s):
        for a,b in ((0,1),(1,0),(1,1)):
            yield (h,a,b)


def cases(p,s,controls=False):
    h = (p+1)//3
    patterns = list(flags(p,s))
    if controls and not square(p,s):
        patterns.extend((h,a,b) for a,b in ((0,1),(1,0),(1,1)))
    for n,a,b in patterns:
        for sign in (1,-1):
            for zero in (0,1):
                yield (p,s,n,a,b,sign,zero)


def tables(cols):
    blocks = []
    for j in range(0,len(cols),8):
        v = [0]
        for col in cols[j:j+8]:
            v += [x^col for x in v]
        blocks.append(v)
    return blocks


def apply(tab,x):
    y = 0
    for block in tab:
        y ^= block[x&255]
        x >>= 8
    return y


class Masks:
    def __init__(self,p,s):
        self.p,self.s,self.h,self.m = p,s,(p+1)//3,p//2
        self.all = (1<<p)-1
        self.qr = sum(1<<j for j in {i*i%p for i in range(1,p)})
        self.image = tables([self.rot(self.qr,j) for j in range(p)])
        self.star = tables([1<<(-j%p) for j in range(p)])
        self.perm = tables([1<<(s*j%p) for j in range(p)])
        self.unperm = tables([1<<(pow(s,-1,p)*j%p) for j in range(p)])
        generator = s if square(p,s) else s*s%p
        self.order = {v:[1<<(v*pow(generator,j,p)%p) for j in range(p//2)] for v in (-1,1)}
        need(sum(self.order[1])==self.qr and sum(self.order[-1])==self.all^1^self.qr, "cosets")

    def rot(self,x,j):
        return (x<<j&self.all)|(x>>(self.p-j))

    def canonical(self,e):
        k = (e&self.qr).bit_count()
        n = (e&~self.qr&~1).bit_count()
        lead = 1 if k>=n else -1
        w = max(k,n)
        value = minimum = pos = 0
        for j,x in enumerate(self.order[lead]):
            value += (self.m if x&e else 0)-w
            if value<minimum:
                minimum,pos = value,j+1
        return lead,pos

    def check(self,xyz,key):
        p,s,n,a,b,sign,zero = key
        e,d,y,g = xyz
        need(all(0<v<self.all for v in xyz) and not (e&d or y&g) and
             e&1==zero and self.canonical(e)==(sign,0),"masks or normalization")
        size = (n,self.h-a if n==self.h else self.h,n,self.h-b if n==self.h else self.h)
        need(tuple(x.bit_count() for x in xyz)==size,"weights")
        need(apply(self.perm,e)==y and apply(self.image,d)^(-a&self.all)==y and
             apply(self.image,e)^(-b&self.all)==g,"images")
        if not square(p,s):
            need(a==b and apply(self.perm,g)==d, "opposite match")
        # Swap the rows and the two labels, and reverse sites to restore the residue unit.
        u,v,w,z = [apply(self.star,x) for x in (y,g,e,d)]
        need(apply(self.unperm,u)==w and apply(self.image,v)^(-b&self.all)==w and
             apply(self.image,u)^(-a&self.all)==z, "inverse multiplier")
        masks = (e,d,self.all^e^d,y,g,self.all^y^g)
        for j in range(1,p):
            equal = sum((x&self.rot(x,j)).bit_count() for x in masks)
            if equal!=2*self.h-2:
                return False,False
        def digits(left,right):
            return [0 if left>>i&1 else 1 if right>>i&1 else 2 for i in range(p)]
        words = digits(e,d),digits(g,y)
        for j in range(1,p):
            vals = Counter((word[(j+i)%p]-word[i])%3 for word in words for i in range(p))
            if [vals[i] for i in range(3)]!=[2*self.h-2,2*self.h,2*self.h]:
                return True,False
        return True,True

    def literal(self,key):
        p,s,n,a,b,sign,zero = key
        need(p==11,"small period")
        out = set()
        raw = 0
        for ix in combinations(range(p),n):
            e = sum(1<<i for i in ix)
            if e&1!=zero:
                continue
            y = apply(self.perm,e)
            d = apply(self.star,apply(self.image,apply(self.star,y)))^(-a&self.all)
            g = apply(self.image,e)^(-b&self.all)
            if e&d or y&g or d.bit_count()!=(self.h-a if n==self.h else self.h) or \
                    g.bit_count()!=(self.h-b if n==self.h else self.h):
                continue
            lead,pos = self.canonical(e)
            if lead!=sign:
                continue
            raw += 1
            if not pos:
                out.add((e,d,y,g))
        need(raw==self.m*len(out),"rotation orbit")
        return out

    def validate(self,raw,key,cut):
        lines = raw.splitlines()
        tag,*values = lines[-1].split()
        args = tuple(map(int,values))
        need(tag=="done" and args[:8]==(*key,cut),"summary")
        totals = args[8:]
        nodes,leaves,scanned,disjoint,sizes,count,real,exact = totals
        need(nodes>=leaves>=0 and leaves<=scanned<=leaves<<cut and
             scanned>=disjoint>=sizes>=count>=real>=exact>=0, "counts")
        seen,paid,pairs = set(),set(),set()
        number = 0
        for line in lines[:-1]:
            tag,*fields = line.split()
            xyz = tuple(map(int,fields))
            if tag=="pair":
                need(xyz not in paid and xyz in pairs,"pair record")
                paid.add(xyz)
                continue
            need(tag=="triple" and xyz not in seen,"duplicate")
            r,v = self.check(xyz,key)
            seen.add(xyz)
            number += r
            if v:
                pairs.add(xyz)
        need(paid==pairs and (count,real,exact)==(len(seen),number,len(pairs)),"recount")
        if self.p==11:
            need(seen==self.literal(key),"control")
        else:
            need(not pairs,"physical witness")
        return totals,seen


def command(binary,key,cut):
    return subprocess.check_output([binary,*map(str,(*key,cut))],text=True,close_fds=False)


def controls(binary):
    p = 11
    tests = triples = 0
    for s in range(2,p-1):
        checker = Masks(p,s)
        for key in cases(p,s,controls=True):
            first = checker.validate(command(binary,key,2),key,2)
            second = checker.validate(command(binary,key,6),key,6)
            need(first[1]==second[1],"cutoffs disagree")
            tests += 1
            triples += len(first[1])
    print("controls",tests,triples,flush=True)


def group(work,binary,s):
    p=59
    checker = Masks(p,s)
    results = []
    totals = [0]*3
    stream = sha256()
    folder = work/f"{s:02d}"
    folder.mkdir(exist_ok=True)
    for i,key in enumerate(cases(p,s)):
        need(not (work/"witness.txt").exists(),"witness pending")
        path = folder/f"{i:02d}.txt"
        cut = 7
        if path.exists():
            raw = path.read_text()
        else:
            need(binary,"missing case")
            try:
                raw = command(binary,key,cut)
            except subprocess.CalledProcessError as exc:
                if "pair " in exc.stdout:
                    store(work/"witness.txt",str(key)+"\n"+exc.stdout)
                raise
        counters,triples = checker.validate(raw,key,cut)
        totals = [a+b for a,b in zip(totals,counters[-3:])]
        stream.update(raw.encode())
        results.append([*key[2:],*counters])
        if not path.exists():
            store(path,raw)
            print("case",*key[1:],*counters[-3:],flush=True)
    need(len(list(folder.glob("*.txt")))==len(results),"extra cases")
    print("verified",s,pow(s,-1,p),len(results),*totals,flush=True)
    return dict(multiplier=s,inverse=pow(s,-1,p),square=square(p,s),
                cases=results,totals=totals,sha256=stream.hexdigest())


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("work",type=Path)
    parser.add_argument("--binary",type=Path)
    parser.add_argument("--multipliers",type=int,nargs="+")
    parser.add_argument("--controls",action="store_true")
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--write",type=Path)
    mode.add_argument("--compare",type=Path)
    args = parser.parse_args()
    binary = args.binary.resolve() if args.binary else None
    selected = args.multipliers or reps(59)
    need(selected==[s for s in reps(59) if s in selected],"multipliers")
    work = args.work
    work.mkdir(exist_ok=True,parents=True)
    with (work/"guard").open("a") as guard:
        fcntl.flock(guard,fcntl.LOCK_EX|fcntl.LOCK_NB)
        os.set_inheritable(guard.fileno(),True)
        need(not (work/"witness.txt").exists(),"witness")
        if args.controls:
            need(binary,"controls require binary")
            controls(binary)
        path = work/"manifest.json"
        if binary:
            store(path,dump(dict(config=config(),binary=digest(binary))))
        need(json.loads(path.read_bytes())["config"]==config(),"changed search")
        data = dict(config=config(),rows=[group(work,binary,s) for s in selected])
        if args.write:
            store(args.write,dump(data))
        else:
            need(json.loads(args.compare.read_bytes())==data,"receipt mismatch")


if __name__=="__main__":
    main()
