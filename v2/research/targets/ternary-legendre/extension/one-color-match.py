"""Small direct tests of the two-color comparison using ordered digit differences."""
from collections import Counter
from itertools import combinations


def need(ok):
    if not ok:
        raise ArithmeticError("two-color control")


def direct(p,a,b):
    x = [0 if i in a else 1 if i in b else 2 for i in range(p)]
    out = []
    for j in range(p):
        v = [0,0,0]
        for i in range(p):
            v[(x[(i+j)%p]-x[i])%3] += 1
        out.append(v)
    return out


def check(p,kind):
    h = (p+1)//3
    tally = Counter()
    for na,nb in ((h,h),(h-1,h),(h,h-1)):
        for places in combinations(range(p),na):
            a = set(places)
            for other in combinations(sorted(set(range(p))-a),nb):
                b = set(other)
                c = {(i+1)%p if kind=="shift" else -i%p for i in b}
                if a&c:
                    continue
                tally["sets"] += 1
                left = direct(p,a,b)
                right = direct(p,a,c)
                def cross(f):
                    return [sum((i+j)%p in f for i in a) for j in range(p)]
                u,v = cross(b),cross(c)
                skew = {1:True,-1:True}
                modular = True
                for j in range(p):
                    x,y = left[j],right[j]
                    same = x[0]+y[0]
                    r = u[j]+u[-j]+v[j]+v[-j]
                    need(same==4*(sum((i+j)%p in a for i in a)+sum((i+j)%p in b for i in b))+
                         r+2*(p-2*na-2*nb))
                    need((same-(2*h-2))%4==r%4)
                    modular &= r%4==0
                    for sign in (1,-1):
                        delta = x[1]-x[2]+sign*(y[1]-y[2])
                        need(delta==3*(u[j]-u[-j]+sign*(v[j]-v[-j])))
                        skew[sign] &= delta==0
                for sign in (1,-1):
                    tally[sign] += skew[sign]
                    if kind=="shift":
                        if sign==1:
                            need(not (skew[sign] and modular))
                        else:
                            need(not skew[sign])
                    else:
                        f = a if sign==1 else b
                        need(skew[sign]==(f=={-i%p for i in f}))
                tally["modular"] += modular
    print(p,kind,tally["sets"],tally[1],tally[-1],tally["modular"])


if __name__=="__main__":
    for p in (5,11):
        for kind in ("shift","reflection"):
            check(p,kind)
