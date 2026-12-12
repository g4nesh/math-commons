"""Check convolution orders by powering coefficient lists in the full cyclic ring."""
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, combinations_with_replacement
from math import isqrt, lcm, prod
from pathlib import Path
import runpy

C = runpy.run_path(str(Path(__file__).with_name("color-quotient.py")))
mul, dagger, inverse = C["mul"], C["dagger"], C["inverse"]
signatures, need = C["signatures"], C["need"]
FACTORS = {
    5: ((5,), ()),
    11: ((31,), (11,)),
    53: ((5, 53, 157, 1613), (2731, 8191)),
    59: ((233, 1103, 2089), (59, 3033169)),
}


def check_factors(p):
    a,b = FACTORS[p]
    q = 1 << (p//2)
    sign = 1 if q%3==1 else -1
    need(len({pow(2,i,p) for i in range(p-1)})==p-1, "primitive root")
    need(prod(a)==q+sign and 3*prod(b)==q-sign, "group sizes")
    need(len(set(a+b))==len(a+b), "square-free")
    for r in a+b:
        need(r>1 and all(r%d for d in range(2,isqrt(r)+1)), "factor")


def power(x,k):
    acc = bytes([1]+[0]*(len(x)-1))
    while k:
        if k&1:
            acc = mul(acc,x)
        x = mul(x,x)
        k >>= 1
    return acc


@cache
def first(x,binary=False):
    a,b = FACTORS[len(x)]
    def passes(k):
        letters = set(power(x,k))
        return letters<={0,1} if binary else len(letters)<=2
    # Test the claimed period and the failure of every maximal proper divisor.
    k = prod(a+b)
    for r in a+b:
        if passes(k//r):
            k //= r
    need(passes(k) and all(not passes(k//r) for r in a+b if k%r==0), "order")
    return k


def check(x,y,inv):
    a,b = FACTORS[len(x)]
    h = mul(x,dagger(x))
    need(h==mul(y,dagger(y)) and inverse(y) is not None, "profile")
    sx,sy = signatures(x),signatures(y)
    u,w,matches = C["compare"](x,inv,sx,y,sy)
    e = first(h,True)
    dx,dy,i,j = map(first,(x,y,u,w))
    need(prod(a)%e==dx%e==dy%e==0, "common order")
    f = (dx//e,dy//e,i,j)
    need(all(prod(b)%k==0 for k in f), "remaining factors")
    need(all(lcm(s,t)==lcm(*f) for s,t in combinations(f,2)), "two suffice")
    for r in b:
        need(sum(k%r==0 for k in f) in (0,3,4), "prime count")
    for d,s in ((dx,sx),(dy,sy)):
        need(len(set(s.values()))==(2 if d==e else 3), "internal repetition")
    need((dx==dy==e)==(len(matches)==5), "five matches")
    need(not matches or dx==dy, "common exponents")
    return (e,*f,len(matches))


def small(p):
    groups = defaultdict(list)
    m = (p+1)//3
    for a in combinations(range(p),m-1):
        if sum(a)%p:
            continue
        for b in combinations([i for i in range(p) if i not in a],m):
            x = bytes(1 if i in a else 2 if i in b else 3 for i in range(p))
            inv = inverse(x)
            if inv is not None:
                groups[mul(x,dagger(x))].append((x,inv))
    counts = Counter()
    for rows in groups.values():
        for (x,inv),(y,_) in combinations_with_replacement(rows,2):
            counts[check(x,y,inv)[-1]] += 1
    print(p,"matches",dict(counts))
    return counts


def example(p,v,a,b,dense=False):
    x = bytes(3 if a>>t&1 else 1 if b>>t&1 else 2 for t in range(p))
    u = bytes(v>>t&1 for t in range(p))
    if dense:
        u = bytes(C["table"][3][t^3] for t in u)
    y = mul(u,x)
    m = (p+1)//3
    for row in (x,y):
        need([row.count(t) for t in (1,2,3)]==[m-1,m,m], "composition")
    inv = inverse(x)
    need(inv is not None, "example unit")
    r = check(x,y,inv)
    need(check(x,dagger(y),inv)==(*r[:3],r[4],r[3],r[5]), "adjoint")
    need(r[-1]==3 and r[3]==1, "example matches")
    print(p,"e, f(X), f(Y), b(U), b(W), matches",r)


if __name__=="__main__":
    for p in FACTORS:
        check_factors(p)
    need(small(5)=={5:4}, "period 5")
    need(small(11)=={0:520,3:1805,5:240}, "period 11")
    example(53,81536280954894,8980810975675902,534735361)
    example(59,42147678219,574773001955313150,133078432256)
    example(59,42147678219,574773001955313150,64147036673,True)
