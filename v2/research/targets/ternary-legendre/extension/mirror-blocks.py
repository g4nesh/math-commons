"""Check reflection block inventories, reduced equations and candidate words."""
from collections import Counter, defaultdict
from itertools import combinations
from math import comb
from pathlib import Path
from argparse import ArgumentParser
from hashlib import sha256
import json
import subprocess

HERE = Path(__file__).resolve().parent


def need(ok, why):
    if not ok:
        raise ValueError(why)


def subsets(mask):
    x = mask
    while True:
        yield x
        if x == 0:
            break
        x = (x-1)&mask


def bits(mask):
    while mask:
        t = mask & -mask
        yield t.bit_length()-1
        mask -= t


class Ring:
    def __init__(self, p, u):
        self.p, self.u, self.h, self.all = p, u, (p+1)//3, (1<<p)-1
        self.cols = [self.rot(u,i) for i in range(p)]
        self.k = [1<<i ^ self.star(self.cols[i]) for i in range(p)]
        need(self.image(self.star(u))==1, "binary unitarity")

    def rot(self, m, i):
        return ((m<<i) & self.all) | (m>>(self.p-i))

    def star(self, m):
        return sum(1<<(-j%self.p) for j in bits(m))

    def image(self, m):
        out = 0
        for j in bits(m):
            out ^= self.cols[j]
        return out

    def fixed(self, m):
        return self.image(m)==self.star(m)

    def dim(self, allowed):
        pivots = {}
        for j in bits(allowed):
            v = self.k[j]
            while v:
                i = v.bit_length()
                if i not in pivots:
                    pivots[i] = v
                    break
                v ^= pivots[i]
        return allowed.bit_count()-len(pivots)

    def skew(self, e, c, pos):
        neg = c ^ pos
        for d in range(1, self.p//2+1):
            a = self.rot(e,d)
            b = self.rot(e,self.p-d)
            yield ((a&pos).bit_count() - (a&neg).bit_count()
                   - (b&pos).bit_count() + (b&neg).bit_count())

    def fill(self, counts, e, f, c):
        p = self.p
        g = self.image(f)
        need(not (f&e or g&self.star(e)) and (f^self.star(g))==c, "physical mask equation")
        residual = list(self.skew(e,c,f&c))
        need(not any(x%4 for x in residual), "quartic skew test")
        counts[3] += 1
        if f.bit_count()!=2*self.h-1-e.bit_count() or g.bit_count()!=f.bit_count():
            return
        counts[4] += 1
        if any(residual):
            return
        counts[5] += 1
        def digits(a,b):
            return [0 if a>>i&1 else 1 if b>>i&1 else 2 for i in range(p)]
        xy = digits(e,f), digits(self.star(e),g)
        for d in range(1,p):
            t = Counter((x[(i+d)%p]-x[i])%3 for x in xy for i in range(p))
            if [t[i] for i in range(3)]!=[2*self.h-2,2*self.h,2*self.h]:
                return
        counts[6] += 1
        raise ValueError(f"literal witness {p} {xy}")

    def literal(self,t):
        # Exhaust E and both pieces of F on small rings, with no elimination.
        stats = {tag:[0]*7 for tag in ("C","S")}
        for e in subsets(self.all^t):
            rest = self.all^t^e
            if not rest or e.bit_count() not in (self.h-1,self.h) or not self.fixed(e):
                continue
            for tag,c in (("C",t),("S",rest)):
                if c.bit_count()%2:
                    continue
                counts = stats[tag]
                counts[0] += 1
                accepted = []
                for x in subsets(t):
                    if tag=="C":
                        ok = all(v%4==0 for v in self.skew(e,c,x))
                    else:
                        # 2 (D E* + E D*) + C E* + E C* = 0 modulo 4.
                        ok = True
                        for d in range(self.p):
                            a,b = self.rot(e,d),self.rot(e,self.p-d)
                            if (2*((x&a).bit_count()+(x&b).bit_count())
                                + (c&a).bit_count()+(c&b).bit_count())%4:
                                ok = False
                                break
                    if ok:
                        accepted.append(x)
                counts[1] += bool(accepted)
                counts[2] += len(accepted)
                for f in subsets(self.all^e):
                    if f ^ self.star(self.image(f)) == c:
                        skew = self.skew(e,c,f&c)
                        if all(v%4==0 for v in skew):
                            need(f&t in accepted,"small-block equation removed a solution")
                            self.fill(counts,e,f,c)
        return stats

    def inventory(self, raw, limit):
        line,*words = raw.splitlines()
        header,*fields = line.split()
        p,u,*dist = map(int,fields)
        need(header=="distribution" and (p,u)==(self.p,self.u) and len(dist)==p+1, "inventory header")
        need(dist==dist[::-1] and dist[0]==1 and sum(dist)==1<<(p//2+1), "weight distribution")
        # Dual = even subcode. The Krawtchouk transform checks every weight.
        for w in range(p+1):
            coeff = sum(n*sum((-1)**j*comb(i,j)*comb(p-i,w-j) for j in range(w+1))
                        for i,n in enumerate(dist))
            expected = 0 if w%2 else dist[w]*sum(dist)
            need(coeff==expected, "MacWilliams identity")
        sizes = Counter()
        blocks = {}
        for line in words:
            tag,t,w,d = line.split()
            t,w,d = map(int,(t,w,d))
            need(tag=="block" and 0<t<=self.all and t.bit_count()==w<=limit and
                 self.fixed(t) and t not in blocks and d==self.dim(self.all^t), "short block")
            blocks[t] = d
            sizes[w] += 1
        need(all(sizes[i]==dist[i] for i in range(1,limit+1)), "inventory totals")
        if p<=11:
            literal = {m for m in range(1,self.all) if m.bit_count()<=limit and self.fixed(m)}
            need(set(blocks)==literal,"powerset blocks")
        return dist,blocks

    def results(self, raw, blocks):
        done, lifts = {}, set()
        checked = {"C":[0]*7,"S":[0]*7}
        for line in raw.splitlines():
            fields = line.split()
            t = int(fields[1])
            need(t in blocks and t not in done, "unexpected or repeated block")
            if fields[0]=="lift":
                e,f = map(int,fields[3:])
                need(fields[2] in checked and e.bit_count() in (self.h-1,self.h) and
                     e<=self.all and f<=self.all and not (e&t) and self.fixed(e), "fixed color")
                c = t if fields[2]=="C" else self.all^e^t
                need(c and not c.bit_count()%2 and (fields[2],e,f) not in lifts,"repeated candidate")
                self.fill(checked[fields[2]],e,f,c)
                lifts.add((fields[2],e,f))
            else:
                need(fields[0]=="done" and len(fields)==19, "summary format")
                w,d,total,*counts = map(int,fields[2:])
                need(w==t.bit_count() and d==blocks[t] and total==1<<d, "block dimension")
                stats = dict(C=counts[:7],S=counts[7:])
                for tag,v in stats.items():
                    need(total>=v[0]>=v[1]>=0 and v[2]==v[1]*(1<<self.dim(t)) and
                         v[3:]==checked[tag][3:] and v[-1]==0, "solution counts")
                if self.p<=11:
                    need(stats == self.literal(t),f"literal small ring {self.u} {t}")
                done[t] = stats
                lifts.clear()
                checked = {"C":[0]*7,"S":[0]*7}
        need(done.keys()==blocks.keys() and not lifts, "missing blocks")
        return done


def command(binary,action,p,u,limit=0,masks=()):
    args = [binary,action,str(p),str(u)]
    if action=="list":
        args.append(str(limit))
    return subprocess.check_output(args,text=True,input="".join(f"{m}\n" for m in masks),close_fds=False)


def small(binary):
    for p in (5,11):
        count = blocks = 0
        for u in range(1, 1<<p):
            if u.bit_count()%2==0 or any((u & (((u<<d)|(u>>(p-d))) & ((1<<p)-1))).bit_count()%2
                                         for d in range(1,p)):
                continue
            ring = Ring(p,u)
            _,items = ring.inventory(command(binary,"list",p,u,p//2),p//2)
            ring.results(command(binary,"solve",p,u,masks=items),items)
            count += 1
            blocks += len(items)
        need(count=={5:5,11:33}[p], "small operators")
        print("small",p,count,"operators",blocks,"blocks",flush=True)
