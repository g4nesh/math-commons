"""Check translated-distance receipts and all archived skew survivors without C++."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from hashlib import sha256
from math import comb
from pathlib import Path
import gzip
import json
import runpy

HERE = Path(__file__).resolve().parent
D = runpy.run_path(str(HERE/"translated-distance.py"))
bits,need,Ring = D["bits"],D["need"],D["Ring"]


def check_word(r,word):
    d,e,f,t,z = word
    p,h = r.p,r.h
    need(all(type(i)==int and 0<=i<=r.all for i in word),"mask range")
    a,b = r.image(e),r.image(f)
    k = e.bit_count()
    need(k in (h-1,h) and a.bit_count()==k and
         f.bit_count()==b.bit_count()==2*h-1-k and not (e&f or a&b),"composition")
    need((e^a)==d and d.bit_count()==6 and sum(bits(d))%p==0,"marked difference")
    need((f^b)==(t|z) and not t&~d and not z&(e|a) and 3<=z.bit_count()<=5 and
         min((t|z).bit_count(),(d^t^z).bit_count())>=6,"other differences")
    x = (e,f,r.all^e^f)
    y = (a,b,r.all^a^b)
    flipped = [r.star(c) for c in x]
    mirror = any(all(r.rot(c,s)==v for c,v in zip(flipped,y)) for s in range(p))
    failure = 0
    for j in range(1,p):
        counts = [0,0,0]
        for colors in (x,y):
            for i,c in enumerate(colors):
                shifted = r.rot(c,j)
                for l,v in enumerate(colors):
                    counts[(l-i)%3] += (shifted&v).bit_count()
        need(sum(counts)==2*p and counts[1]==counts[2],"directed skew")
        if not failure and counts[0]!=2*h-2:
            failure = j
    need(failure,"possible pair requires review")
    return z.bit_count()-3,mirror,failure


def check(path):
    data = json.loads(path.read_bytes())
    p = data["period"]
    need(p in (53,59) and data["config"]==D["config"](),"source pins")
    raw = gzip.decompress(path.with_name(path.stem+"-skew.json.gz").read_bytes())
    need(sha256(raw).hexdigest()==data["finalists_sha256"],"archive digest")
    groups = json.loads(raw)
    supports = D["I"]["SHORT"]["masks"](p)
    need([row["support"] for row in data["rows"]]==supports and
         len(groups)==len(supports),"support coverage")
    failures = Counter()
    reflected = 0
    for u,row,records in zip(supports,data["rows"],groups):
        need(len(bytes.fromhex(row["sha256"]))==32,"stream digest format")
        plan = D["T"]["plan"](p,u)
        need(len(row["cases"])==len(plan),"shift coverage")
        by_shift = defaultdict(list)
        for q,*word in records:
            by_shift[q].append(tuple(word))
        order = [ss[0] for v,ss in plan for _ in by_shift.get(ss[0],())]
        need([q for q,*_ in records]==order,"shift order")
        for (v,ss),case in zip(plan,row["cases"]):
            q,mult,m,small,large,*counts,mirrors = case
            r = Ring(p,v)
            need((q,mult)==(ss[0],len(ss)) and 0<=m<=r.all and m.bit_count()%2==0 and
                 m^r.image(m)==r.all^1,"operator")
            need(min(small,large)>=0 and (small+large)*p<=comb(p,6) and len(counts)==3,
                 "marked sets")
            for i,c in enumerate(counts):
                upper = small*comb(p-r.h-2,3+i)+large*comb(p-r.h-3,3+i)
                need(len(c)==6 and all(type(t)==int for t in c) and 0<=c[0]<=upper and
                     c[0]<=c[1]<=64*c[0] and c[1:]==sorted(c[1:],reverse=True) and c[-1]==0,
                     "counter bounds")
            exact = [0,0,0]
            flips = 0
            words = by_shift[q]
            need(len(set(words))==len(words),"duplicate word")
            for word in words:
                i,flag,lag = check_word(r,word)
                exact[i] += 1
                flips += flag
                failures[lag] += 1
            need(exact==[c[4] for c in counts] and flips==mirrors,"survivor counts")
            reflected += flips
        totals = [[sum(col) for col in zip(*(c[j] for c in row["cases"]))] for j in (5,6,7)]
        need(totals==row["totals"],"aggregate counts")
    print(p,"skew",sum(failures.values()),"reflected",reflected,
          "first agreement failures",dict(sorted(failures.items())))


if __name__=="__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("receipts",type=Path,nargs="+")
    for file in parser.parse_args().receipts:
        check(file)
