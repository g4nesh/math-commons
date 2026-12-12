"""Enumerate small two-dimensional subcodes by two complementary information sets."""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import json
import runpy

HERE = Path(__file__).resolve().parent
SHORT = runpy.run_path(str(HERE/"mirror-blocks-run.py"))
Ring,need = SHORT["M"]["Ring"], SHORT["need"]


def reduced(words,allowed):
    basis = {}
    for word in words:
        x = word
        for i,row in basis.items():
            if x&i:
                x ^= row
        rem = x&allowed
        if not rem:
            need(not x,"projection has a kernel")
            continue
        i = rem&-rem
        for j,row in basis.items():
            if row&i:
                basis[j] ^= x
        basis[i] = x
    return basis


def lists(ring):
    first = reduced(ring.k,ring.all)
    left = sum(first)
    right = ring.all^left
    second = reduced(first.values(),right)
    need(len(first)==len(second)==ring.p//2,"rank")
    words = set()
    for projection,basis in ((left,first),(right,second)):
        pivot = sum(basis)
        need(all(x&pivot==i for i,x in basis.items()),"information set")
        # The second projection has one additional coordinate. Inspect all
        # words with at most five of its independent coordinates selected.
        for k in range(1,6):
            for rows in combinations(basis.values(),k):
                x = 0
                for r in rows:
                    x ^= r
                if x.bit_count()<=10:
                    words.add(x)
    need(all(not x.bit_count()%2 and ring.fixed(x) for x in words),"even fixed words")
    return sorted(words,key=lambda x:(x.bit_count(),x))


def planes(ring,words):
    out = []
    for x,y in combinations(words,2):
        z = x^y
        d = (x|y).bit_count()
        if d<=14 and (z.bit_count(),z)>(y.bit_count(),y):
            need(d%2==0 and not (x&y).bit_count()%2 and ring.fixed(z),"plane parity")
            out.append((d,x,y,z))
    need(len(out)==len(set(out)), "repeated plane")
    return sorted(out)


def group(p,row,work=None):
    u = row["support"]
    ring = Ring(p,u)
    words = lists(ring)
    small = Counter(x.bit_count() for x in words)
    need(all(small[k]==row["weights"][k] for k in (2,4,6,8,10)),"weight mismatch")
    need(min(small)>=(6 if p==53 else 8),"low weight")
    if work:
        file = work/f"{p}-{u}"/"inventory.txt"
        need(SHORT["digest"](file)==row["inventory_sha256"],"old inventory hash")
        saved = {int(s.split()[1]) for s in file.read_text().splitlines()[1:]
                 if int(s.split()[2]) in (2,4,6,8,10)}
        need(saved==set(words),"short list mismatch")
    items = planes(ring,words)
    profiles = Counter((d,x.bit_count(),y.bit_count(),z.bit_count()) for d,x,y,z in items)
    print(p,u,dict(small),dict(sorted(profiles.items())),flush=True)
    return dict(support=u,weights=[small[k] for k in (2,4,6,8,10)],
                words_sha256=sha256(SHORT["dump"](words).encode()).hexdigest(),
                planes=items,profiles=[[*key,n] for key,n in sorted(profiles.items())])


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--short-work",type=Path)
    out = parser.add_mutually_exclusive_group(required=True)
    out.add_argument("--write",type=Path)
    out.add_argument("--compare",type=Path)
    args = parser.parse_args()
    names = ["mirror-distance-inventory.py","mirror-blocks-53.json","mirror-blocks-59.json"]
    data = dict(schema=1,sources={**SHORT["sources"](),**{f:SHORT["digest"](HERE/f) for f in names}})
    for p in (53,59):
        receipt = json.loads((HERE/f"mirror-blocks-{p}.json").read_bytes())
        need(receipt["period"]==p and receipt["config"]==dict(limit=12,schema=1,sources=SHORT["sources"]())
             and [r["support"] for r in receipt["rows"]]==SHORT["masks"](p),"source census")
        data[str(p)] = [group(p,r,args.short_work) for r in receipt["rows"]]
        print(p,"planes",dict(Counter(item[0] for row in data[str(p)] for item in row["planes"])))
    output = SHORT["dump"](data)
    if args.write:
        SHORT["store"](args.write,output)
    else:
        need(output==args.compare.read_text(),"changed inventory")


if __name__=="__main__":
    main()
