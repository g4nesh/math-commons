"""Rule out a common color with a single nonreal lag of magnitude 10 at 59."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, factorial, isqrt

P,H,A = 59,20,10
K = range(1,30)
SCALE = 10**8
ERR = 2


def need(ok,msg):
    if not ok:
        raise ArithmeticError(msg)


def sine_table():
    # Machin's formula, bracketing each alternating series after 12 and 13 terms.
    def atan(q,n):
        return sum(F((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(n))
    lo = 16*atan(5,12)-4*atan(239,13)
    hi = 16*atan(5,13)-4*atan(239,12)
    pi = F(3141592653589,10**12)
    need(pi<lo<hi<pi+F(1,10**12),"pi")
    table = [0]*P
    for i in K:
        x = 2*i*pi/P
        # sin is 1-Lipschitz. The tail terms decrease in magnitude.
        left = sum((-1)**j*x**(2*j+1)/factorial(2*j+1) for j in range(16))
        right = left+x**33/factorial(33)
        n = int(SCALE*left)
        need(n>ERR and n-ERR<SCALE*(left-F(1,10**12)) and
             SCALE*(right+F(1,10**12))<n+ERR,"sine interval")
        table[i],table[P-i] = n,-n
    return table


def trial():
    # Fix the first nonzero coefficient positive. A repeated index means +2.
    for w in range(1,5):
        for positions in combinations(K,w):
            for signs in product((1,-1),repeat=w-1):
                yield (positions[0],)+tuple(i*t for i,t in zip(positions[1:],signs))
    for i in K:
        yield (i,i)


def possible(v,s):
    for k in K:
        z = sum(s[(k*j)%P] for j in v)
        low = max(0,abs(z)-len(v)*ERR)
        if A*A*(3*(s[k]-ERR)**2+low**2)>H*H*SCALE**2:
            return False
    return True


def trace_upper(v,s,r):
    # Bound sum (1+rH_k) A_k for r=0 or -1. Omit negative terms.
    total = F(0)
    for k in K:
        z = sum(s[(k*j)%P] for j in v)
        low = max(0,abs(z)-len(v)*ERR)
        b = 3+F(low,s[k]+ERR)**2
        m = H**2*SCALE**2-A*A*(3*(s[k]-ERR)**2+low**2)
        need(m>=0,"violated discriminant")
        upper = (2*H+F(2*(1+isqrt(m)),SCALE))/b
        bottom = z-len(v)*ERR
        hmin = F(bottom,s[k]+(ERR if bottom>=0 else -ERR))
        need(r in (-1,0),"multiplier")
        total += max(0,1+r*hmin)*upper
    return total


def main():
    s = sine_table()
    need((4*H*H*(P-1)-6*P*A*A)//(2*P*A*A)==4,"coefficient bound")
    counts = Counter()
    survivors = []
    for v in trial():
        counts["all"] += 1
        if sum(v)%P not in (0,3,P-3):
            continue
        counts["principal"] += 1
        if possible(v,s):
            survivors.append(v)
    need(counts["all"]==sum(comb(29,j)*2**(j-1) for j in range(1,5))+29,"enumeration")
    need(survivors==[(3,),(27,29)],"survivors")
    print(dict(counts),survivors)
    for v,w,r in [((3,),1,-1),((27,29),-1,0)]:
        need((H*sum(v)-w)%P==0,"augmentation")
        target = H*(P-H-r*w)//2
        upper = trace_upper(v,s,r)
        need(upper<target,"trace bound")
        print(v,"multiplier",r,"target",target,"strict upper",int(upper)+1)


if __name__=="__main__":
    main()
