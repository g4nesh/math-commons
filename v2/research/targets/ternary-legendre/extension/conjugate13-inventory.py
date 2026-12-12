"""Inventory differences from a conjugate reversal with a nonzero fixed-letter difference."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import json
import runpy

HERE = Path(__file__).resolve().parent
I = runpy.run_path(str(HERE/"mirror-distance-inventory.py"))
SHORT,Ring,need = I["SHORT"],I["Ring"],I["need"]
bits,subsets = SHORT["M"]["bits"],SHORT["M"]["subsets"]
digest,dump,store = SHORT["digest"],SHORT["dump"],SHORT["store"]


def small_masks(r,limit):
    # Complementary information sets for the even image of K.
    first = I["reduced"](r.k,r.all)
    second = I["reduced"](first.values(),r.all^sum(first))
    words = set()
    for basis in (first,second):
        need(len(basis)==r.p//2 and all(v&sum(basis)==j for j,v in basis.items()),"basis")
        for k in range(1,limit//2+1):
            for part in combinations(basis.values(),k):
                v = 0
                for x in part:
                    v ^= x
                if v.bit_count()<=limit:
                    words.add(v)
    return sorted(words)


def extensions(r,h,limit):
    # Eliminate the sites of h. Save a particular preimage along with
    # each reduced vector, including dependencies within h.
    basis = {}
    kernel = [0]
    def reduce(v,x=0):
        for bit,(y,z) in basis.items():
            if v&bit:
                v ^= y
                x ^= z
        return v,x
    for j in bits(h):
        v,x = reduce(r.k[j],1<<j)
        if v:
            basis[v&-v] = v,x
        else:
            kernel += [x^a for a in kernel]
    need(h in kernel,"fixed word")
    target,pre = reduce(h)
    if not target:
        for y in kernel:
            yield pre^y
    bound = limit-h.bit_count()
    if not bound:
        return
    # The outside sites of T are the common support of both moving colors.
    entries = [reduce(r.k[j],1<<j) for j in bits(r.all^h)]
    def generate(k):
        for sites in combinations(range(len(entries)),k):
            v = x = 0
            for j in sites:
                e,f = entries[j]
                v ^= e
                x ^= f
            yield sites,v,x
    for w in range(1,bound+1):
        # Split the ordered set after its first floor(w/2) elements.
        table = defaultdict(list)
        for idx,v,x in generate(w//2):
            table[v].append((idx[-1] if idx else -1,x))
        for idx,v,x in generate(w-w//2):
            for j,y in table.get(v^target,()):
                if j<idx[0]:
                    for z in kernel:
                        yield pre^x^y^z


def candidates(r,words,limit):
    found = []
    for h in words:
        for t in extensions(r,h,limit):
            s = t^h
            d = (h|t).bit_count()
            need(t<=r.all and t>0 and 0<d<=limit and r.star(r.image(t))==s,"preimage")
            found.append((d,h,t))
    need(len(found)==len(set(found)) and {(d,h,t^h) for d,h,t in found}==set(found),
         "duplicate or missing conjugate")
    return sorted(found)


def small():
    for p in (5,11):
        units = total = 0
        for u in range(1,1<<p):
            if not u.bit_count()%2 or any((u&((u<<j)|(u>>(p-j)))).bit_count()%2 for j in range(1,p)):
                continue
            r = Ring(p,u)
            words = small_masks(r,p-1)
            expected = []
            for t in range(1,r.all):
                s = r.star(r.image(t))
                if t!=s:
                    expected.append(((s|t).bit_count(),s^t,t))
            need(candidates(r,words,p)==sorted(expected),"small difference list")
            units += 1
            total += len(expected)
        print("direct",p,units,total,flush=True)


def group(p,row,limit):
    r = Ring(p,row["support"])
    words = small_masks(r,limit)
    dist = Counter(h.bit_count() for h in words)
    need(all(dist[w]==row["weights"][w] for w in range(2,limit+1,2)) and
         all(w%2==0 for w in dist),"weight distribution")
    result = candidates(r,words,limit)
    hist = Counter((d,h.bit_count()) for d,h,t in result)
    print(p,r.u,len(words),dict(sorted(hist.items())),flush=True)
    return dict(support=r.u,weights=[dist[k] for k in range(2,limit+1,2)],
                sha256=sha256(dump(words).encode()).hexdigest(),items=result)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--limit",type=int,choices=(10,11,12,13),default=12)
    output = parser.add_mutually_exclusive_group(required=True)
    output.add_argument("--write",type=Path)
    output.add_argument("--compare",type=Path)
    args = parser.parse_args()
    small()
    names = ("mirror-distance-inventory.py","conjugate13-inventory.py",
             "mirror-blocks-53.json","mirror-blocks-59.json")
    pins = {**SHORT["sources"](),**{f:digest(HERE/f) for f in names}}
    data = dict(schema=1,limit=args.limit,sources=pins)
    for p in (53,59):
        old = json.loads((HERE/f"mirror-blocks-{p}.json").read_bytes())
        need(old["period"]==p and old["config"]["sources"]==SHORT["sources"]() and
             [r["support"] for r in old["rows"]]==SHORT["masks"](p),"support inventory")
        rows = [group(p,row,args.limit) for row in old["rows"]]
        data[str(p)] = rows
        print(p,dict(Counter(d for row in rows for d,h,t in row["items"])),flush=True)
    if args.write:
        store(args.write,dump(data))
    else:
        need(args.compare.read_text()==dump(data),"receipt mismatch")


if __name__=="__main__":
    main()
