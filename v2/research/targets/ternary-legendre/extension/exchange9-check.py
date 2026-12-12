"""Independent lag and reflection checks for the distance-nine exchange lists."""
from collections import Counter
from pathlib import Path
import gzip
import json

HERE=Path(__file__).resolve().parent


def check(p):
    full=(1<<p)-1
    h=(p+1)//3

    def rotate(x,t):
        return ((x<<t)&full)|(x>>(p-t))

    def reverse(x):
        return sum((x>>i&1)<<(-i%p) for i in range(p))

    data=json.loads(gzip.decompress((HERE/f"exchange9-{p}.json.gz").read_bytes()))
    for j,w in enumerate((6,8)):
        stats=Counter()
        lags=Counter()
        for group in data["rows"]:
            for case in group["cases"]:
                block=case["blocks"][j]
                seen=skew=0
                for e,f,b,t in block["words"]:
                    if (e^b).bit_count()!=w or ((e^b)|(f^t)).bit_count()!=9:
                        raise ValueError("distance")
                    seen+=1
                    g=full^b^t
                    rows=[(e,f,full^e^f),(b,g,t)]
                    if any(sum((rotate(a,r)&c).bit_count()-(rotate(c,r)&a).bit_count()
                               for a,c,_ in rows) for r in range(1,p//2+1)):
                        continue
                    skew+=1
                    a,c=reverse(e),reverse(f)
                    reflections=sum(rotate(a,r)==b and rotate(c,r)==g for r in range(p))
                    stats["reflected" if reflections==1 else "other"]+=1
                    for r in range(1,p//2+1):
                        if sum((rotate(a,r)&a).bit_count() for row in rows for a in row)!=2*h-2:
                            lags[r]+=1
                            break
                    else:
                        raise ArithmeticError("possible physical witness")
                if [seen,skew,0]!=block["counts"][-3:]:
                    raise ValueError("lag counters")
                stats["balanced"]+=seen
        print(p,w,dict(stats),dict(sorted(lags.items())),flush=True)


if __name__=="__main__":
    for p in (53,59):
        check(p)
