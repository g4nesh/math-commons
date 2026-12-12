"""Integer winding certificates for a shared color, split by signed overlaps."""
from collections import Counter
from itertools import combinations, product
from math import comb
from pathlib import Path
import runpy

BASE=runpy.run_path(str(Path(__file__).with_name("shared-winding-bound.py")))
need=BASE["need"]


def splits(n,r):
    for t in combinations(range(1,n),r-1):
        yield tuple(b-a for a,b in zip((0,*t),(*t,n)))


def patterns(c,cap):
    for r in range(1,c-cap):
        for lengths in splits(c,r):
            edges=c-r
            for sense in (1,-1):
                for d in range((edges-cap-1)//2+1):
                    for bad in combinations(range(edges),d):
                        for signs in product((1,-1),repeat=r):
                            if not c%2 and signs[0]<0:
                                continue
                            runs=[]
                            k=0
                            for m,x in zip(lengths,signs):
                                a=[x]
                                for _ in range(m-1):
                                    a.append(a[-1]*sense*(-1 if k in bad else 1))
                                    k+=1
                                runs.append(tuple(a))
                            if sum(map(sum,runs))!=c%2:
                                continue
                            yield tuple(runs)


CASES=((53,10,4),(53,12,6),(59,12,7),(59,13,10))


def shape_counts(c,limit):
    # Alternatively choose a sign string first, and then r-1 breaks.
    counts=Counter()
    for signs in product((1,-1),repeat=c):
        if sum(signs)!=c%2 or (not c%2 and signs[0]<0):
            continue
        a=sum(x==y for x,y in zip(signs,signs[1:]))
        b=c-1-a
        for cut_a in range(a+1):
            for cut_b in range(b+1):
                if abs(a-cut_a-b+cut_b)>limit:
                    counts[cut_a+cut_b+1]+=comb(a,cut_a)*comb(b,cut_b)
    return counts


def inventory(p,c,limit):
    need(1<=c-limit-1<=5)
    full=(1<<p)-1
    center=pow(c,-1,p)
    def rot(x,k):
        return ((x<<k)&full)|(x>>(p-k))
    def rev(x):
        return int(f"{x:0{p}b}"[::-1],2)
    def mask(sites):
        return sum(1<<j for j in sites)
    kept=Counter()
    stats=Counter()
    counts=shape_counts(c,limit)
    need(counts==Counter(map(len,patterns(c,limit))))
    spaces={r:list(splits(p-c,r)) for r in counts}
    # Only group equivalent sign strings before assigning gaps.
    for runs in patterns(c,limit):
        r=len(runs)
        def normalize(seq):
            if not c%2 and seq[0][0]<0:
                return tuple(tuple(-x for x in t) for t in seq)
            return seq
        revseq=tuple(tuple(reversed(t)) for t in reversed(runs))
        forms={normalize(row[j:]+row[:j]) for row in (runs,revseq) for j in range(r)}
        if runs!=min(forms):
            continue
        multiple=len(forms)
        stats["shapes"]+=multiple
        total=sum(map(sum,runs))
        need(total==c%2)
        moment=sum(i*v for i,v in enumerate(sum(runs,())))
        step=[sum(map(sum,runs[j+1:])) for j in range(r-1)]
        # Insert gaps into the first moment of the string without gaps.
        u,v,w,t=(step+[0]*4)[:4]
        stats["placed"]+=multiple*len(spaces[r])
        for gaps in spaces[r]:
            if not total:
                if (moment+(gaps[0]*u if r>=2 else 0)+(gaps[1]*v if r>=3 else 0)
                    +(gaps[2]*w if r>=4 else 0)+(gaps[3]*t if r>=5 else 0))%p:
                    continue
            stats["moment"]+=multiple
            j=0
            positive=[]
            negative=[]
            for signs,gap in zip(runs,gaps):
                for sign in signs:
                    (positive if sign>0 else negative).append(j)
                    j+=1
                j+=gap
            need(j==p and (total or (sum(positive)-sum(negative))%p==0))
            shift=-(sum(positive)+sum(negative))*center%p
            a,b=rot(mask(positive),shift),rot(mask(negative),shift)
            x,y=rot(rev(a),1),rot(rev(b),1)
            if a|b==x|y:
                stats["reflected"]+=multiple
                continue
            key=min((a,b),(x,y)) if total else min((a,b),(b,a),(x,y),(y,x))
            kept[key]+=multiple
    for (a,b),count in kept.items():
        block=a|b
        need(count==2*(block&~rot(block,1)).bit_count())
        need(abs((block&rot(block,1)).bit_count()-2*((a&rot(b,1)).bit_count()+
                       (b&rot(a,1)).bit_count()))>limit)
    need(stats["shapes"]==sum(counts.values()))
    need(stats["placed"]==sum(v*comb(p-c-1,r-1) for r,v in counts.items()))
    need(stats["moment"]==stats["reflected"]+sum(kept.values()))
    stats["distinct"]=len(kept)
    return kept.keys(),stats


# Period, shared size and extra agreements map to q, alpha, beta, r, f, g, x.
CAPPED={
    (53,17,10):(1,0,0,3,0,0,0),
    (53,18,10):(5,-1,0,0,0,0,6),
    (53,17,12):(1,-1,-2,3,0,0,1),
    (53,18,12):(2,1,2,0,0,0,3),
    (59,20,12):(7,-23,-7,0,0,3,9),
    (59,20,13):(17,-16,-38,51,3,0,30),
}


def profile(p,e,c,coeff):
    # One intercept per a, allowing every compatible b and m.
    h=(p+1)//3
    s=p-e-c
    K=2*e-h-1
    t=e//2 if s%2 else 2
    u=4 if e==h-1 else 2
    q,alpha,beta,r,f,g,x=coeff
    need(q>0 and 0<=r<=3*q and min(f,g,x)>=0)
    N=(4*h*s-s*s+K*(s%2))//2
    upper=q*N+alpha*(c//2)+beta*(s//2)-(3*q-r)*t-q*(c*s//2)
    upper+=f*(c*s//2-u)+g*(e*c//2-2)+x*comb(c,2)
    values={}
    for a in range(1-c,c):
        costs=[]
        for m in range(e):
            b=K-3*m-a
            if abs(b)>=s:
                continue
            i=(m+e)%2
            v=(a+c)%2
            costs.append(q*(b*b+a*b)-alpha*a-beta*b+r*i+f*(v-a*b)-g*m*a+x*abs(a))
        need(costs)
        values[a]=min(costs)
    return upper,values,6*q


def overlaps(p,x,y):
    # Count signed pairs at the positive representative of each lag.
    b=x|y
    full=(1<<p)-1
    def rot(a,j):
        return ((a<<j)&full)|(a>>(p-j))
    return tuple(sorted((b&rot(b,j)).bit_count()-2*((x&rot(y,j)).bit_count()+
                       (y&rot(x,j)).bit_count()) for j in range(1,p//2+1)))


# q, beta, r, f, g when the signed list is known. Alpha and x are zero.
FIXED=[(1,-2,3,0,0),(1,-1,0,0,0),(17,-38,51,3,6),
       (8,-8,24,3,9),(32,-28,36,9,15)]


def bound(p,e,c,limit,histograms):
    upper,cost,d=profile(p,e,c,CAPPED[p,e,c])
    low=2*((upper-(p//2)*min(cost[a] for a in range(-limit,limit+1)))//d)
    choices=[profile(p,e,c,(q,0,b,r,f,g,0)) for q,b,r,f,g in FIXED]
    high=max(min(2*((u-sum(v[a] for a in values))//w) for u,v,w in choices)
             for values in histograms)
    print("bounds",p,e,c,low,high,flush=True)
    return max(low,high)


def main():
    results={}
    for p,c,limit in CASES:
        items,stats=inventory(p,c,limit)
        histograms=set()
        for x,y in items:
            a=overlaps(p,x,y)
            need(sum(a)==-(c//2) and max(abs(a[0]),abs(a[-1]))>limit)
            histograms.add(a)
        print("lists",p,c,stats,len(histograms),flush=True)
        for key in CAPPED:
            if (key[0],key[2])==(p,c):
                results[key]=bound(*key,limit,histograms)
        del items,histograms
    need(set(results)==set(CAPPED))
    for p in (53,59):
        h=(p+1)//3
        for e in (h-1,h):
            sizes={}
            for c in range(7,p-e-6):
                if c==8 or ((p==53 or e==h-1) and c%2):
                    continue
                if (p,e,c) in results:
                    sizes[c]=results[p,e,c]
                else:
                    sizes[c]=BASE["bound"](p,e,p-e-c)
            value=max(sizes.values())
            print("maximum",p,e,value,[c for c,v in sizes.items() if v==value])
            need(value<=(156 if p==53 else 194))


if __name__=="__main__":
    main()
