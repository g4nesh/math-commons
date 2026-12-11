"""Independent global counts of period-59 deficient masks at the first two moments."""
from math import comb
from pathlib import Path
import gzip
import json

p, k = 59, 19
# Keys are centroid numerator and quadratic moment modulo p.
ways = [dict() for _ in range(k + 1)]
ways[0][0,0] = 1
for j in range(p):
    square = j*j % p
    for size in range(min(k,j+1), 0, -1):
        new = ways[size]
        for (s,q), count in ways[size-1].items():
            key = ((s+j) % p,(q+square) % p)
            new[key] = new.get(key,0) + count
# A reflection-fixed mask has zero plus nine complete opposite pairs.
pairs = [[0]*p for _ in range(10)]
pairs[0][0] = 1
for i in range(1,30):
    for size in range(min(i,9),0,-1):
        for q,count in enumerate(pairs[size-1]):
            pairs[size][(q + 2*i*i) % p] += count
assert sum(ways[k].get((0,q),0) for q in range(p)) == comb(59,19)//59
assert sum(pairs[9]) == comb(29,9)
receipt = Path(__file__).with_name("one-split-six-physical59.json.gz")
groups = json.loads(gzip.decompress(receipt.read_bytes()))["groups"]
assert len(groups) == 2 and {g["variance"] for g in groups} == {1,2}
for group in groups:
    v = group["variance"]
    total=ways[k][0,v]; reflected=pairs[9][v]
    assert (total+reflected)%2==0
    cuts = [raw.splitlines()[-1].split() for raw in group["cuts"]]
    assert len(cuts)==60 and {(int(c[1]),int(c[2])) for c in cuts} == {
        (split,part) for split in range(20) for part in range(3)}
    assert all(c[0]=="cut" and c[3]=="3" for c in cuts)
    assert sum(int(c[6]) for c in cuts)==(total+reflected)//2
    print(v,total,reflected,(total+reflected)//2)
