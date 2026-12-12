"""Classify exact skew survivors at distance eight by direct reflection."""
from collections import Counter
from pathlib import Path
import json

HERE=Path(__file__).resolve().parent


def check(p,block):
    def rotate(mask,t):
        return ((mask<<t)&full)|(mask>>(p-t))

    def reverse(mask):
        return sum(1<<((-i)%p) for i in range(p) if mask>>i&1)

    full=(1<<p)-1
    h=(p+1)//3
    data=json.loads((HERE/f"exchange8-{p}.json").read_bytes())
    width=6+2*block
    first=Counter()
    words=0
    for group in data["rows"]:
        for case in group["cases"]:
            section=case["blocks"][block]
            balanced=skew=0
            for d,e,f,b,t in section["words"]:
                if d!=8:
                    continue
                balanced+=1
                g=full^b^t
                if (e^b).bit_count()!=width or ((e^b)|(f^t)).bit_count()!=8:
                    raise ValueError("distances")
                rows=[(e,f,full^e^f),(b,g,t)]
                # Each skew test uses the first two colors in the unreversed rows.
                ok=True
                for j in range(1,p//2+1):
                    if sum((rotate(a,j)&c).bit_count()-(rotate(c,j)&a).bit_count()
                           for a,c,_ in rows):
                        ok=False
                        break
                if not ok:
                    continue
                skew+=1
                re,rf=reverse(e),reverse(f)
                if sum(rotate(re,j)==b and rotate(rf,j)==g for j in range(p))!=1:
                    raise ValueError("expected a single simultaneous reflection")
                for j in range(1,p//2+1):
                    agreements=sum((rotate(a,j)&a).bit_count() for row in rows for a in row)
                    if agreements!=2*h-2:
                        first[j]+=1
                        break
                else:
                    raise ValueError("possible physical pair")
            if [balanced,skew,0]!=section["counts"][-1][-3:]:
                raise ValueError("operator counters")
            words+=balanced
    print(p,width,words,sum(first.values()),dict(sorted(first.items())))


if __name__=="__main__":
    for period in (53,59):
        for index in range(2):
            check(period,index)
