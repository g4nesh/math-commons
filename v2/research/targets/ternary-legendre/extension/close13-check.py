"""Rebuild the translated mask inventory without exponentiation and replay saved checks."""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from itertools import combinations
from math import comb
from pathlib import Path
import json
import runpy

HERE = Path(__file__).resolve().parent
M = runpy.run_path(str(HERE/"close13.py"))
need,bits,Ring = M["need"],M["bits"],M["Ring"]


def rooted(p,w):
    # Start with one site at the origin. Center the sum of the sites,
    # counting all w possible choices of the origin in each orbit.
    v = pow(w,-1,p)
    result = Counter()
    for rest in combinations(range(1,p),w-1):
        shift = -v*sum(rest)
        result[sum(1<<((i+shift)%p) for i in (0,*rest))] += 1
    need(set(result.values())=={w} and p*len(result)==comb(p,w),"rooted masks")
    return sorted(((d,list(bits(d))) for d in result),key=lambda row:row[1])


def check(row,r,words,binary):
    p,u = r.p,r.u
    h = r.h
    # The mean of the positions of a 13-set moves just like a single site.
    mean = sum(bits(u))*pow(13,-1,p)%p
    centered = {(i-mean)%p for i in bits(u)}
    sym = [a for a in range(1,p) if {a*i%p for i in centered}==centered]
    covered = set()
    actual = {str(k):Counter() for k in (h-1,h)}
    selected = set()
    first = set()
    for q,n,m,small,large in row["operators"]:
        orbit = {(a*(mean+q)-mean)%p for a in sym}
        need(q==min(orbit) and n==len(orbit) and not covered&orbit,"shift partition")
        covered.update(orbit)
        need(0<m<r.all and m.bit_count()%2==0 and
             m^r.rot(r.image(m),q)==r.all^1,"primitive inverse")
        columns = [r.rot(m,i) for i in range(p)]
        counts = Counter()
        for d,sites in words:
            z = 0
            for j in sites:
                z ^= columns[j]
            if z.bit_count()!=(z^d).bit_count():
                continue
            for a in (z,z^r.all):
                k = a.bit_count()
                if k not in (h-1,h):
                    continue
                b = r.image(a)
                need(a^r.rot(b,q)==d,"image")
                actual[str(k)][str(M["dimension"](r,a,b))] += 1
                counts[k] += 1
                if k not in first:
                    selected.add((q,d,a))
                    first.add(k)
        need([counts[h-1],counts[h]]==[small,large],"case counts")
    need(covered==set(range(p)) and actual==row["spaces"],"case or dimension coverage")
    audit = row["audits"]
    keys = {(q,d,a) for q,d,a,c in audit}
    need(len(keys)==len(audit) and selected<=keys,"sample selection")
    text = ""
    expected = []
    masks = []
    index = 2+M["MIN_LAG"]
    for q,d,a,c in audit:
        b = r.image(a)
        need(a^r.rot(b,q)==d and (c[index] or (q,d,a) in selected),"sample mask")
        text += "case "+" ".join(map(str,[a,b,*c]))+"\n"
        expected.append(c)
        masks.append(a)
    need(sha256(text.encode()).hexdigest()==row["audit_sha256"],"sample hash")
    if binary:
        raw = M["run"](binary,"join",r,masks)
        need(M["parse"](r,raw,masks)==(expected,set()) and raw==text,"literal rejoin")
    for k,spaces in actual.items():
        c = row["totals"][k]
        need(c[0]==sum(int(size)*n for size,n in spaces.items()) and
             c==sorted(c,reverse=True) and len(c)==3+p//2 and c[-1]==0,"coverage or pairs")
        late = [v[index:] for _,_,a,v in audit if str(a.bit_count())==k]
        need(c[index:]==[sum(v[j] for v in late) for j in range(len(c)-index)],"late counts")


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("receipts",nargs="+",type=Path)
    parser.add_argument("--binary",type=Path)
    args = parser.parse_args()
    binary = args.binary.resolve() if args.binary else None
    for path in args.receipts:
        data = json.loads(path.read_bytes())
        p,w,rows = (data[k] for k in ("period","difference","rows"))
        need(data["config"]==M["settings"]() and p in (53,59) and w in (2,4,6),"scope")
        need([r["support"] for r in rows]==M["SHORT"]["masks"](p),"support coverage")
        words = rooted(p,w)
        need(len(words)==data["centered"],"number of differences")
        for row in rows:
            check(row,Ring(p,row["support"]),words,binary)
        print(p,w,[sum(sum(row["spaces"][str(k)].values()) for row in rows)
                   for k in ((p+1)//3-1,(p+1)//3)],sum(len(row["audits"]) for row in rows),
              [sum(col) for col in zip(*(t for row in rows for t in row["totals"].values()))],flush=True)


if __name__=="__main__":
    main()
