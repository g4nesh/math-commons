"""Exact checks, no assumed physical mate. Run with python3 -IB."""
from math import gcd

G = [pow(2, j, 53) for j in range(52)]
assert sorted(G) == list(range(1, 53))
word = '00110111202112110002121020120102121000221221012220220'  # conjugate.md
assert [word.count(d) for d in '012'] == [17,18,18]

def profile(t):
    if t == 'word':
        w = list(map(int, word))
        return [[sum((w[(j+s)%53]-x)%3 == d for j,x in enumerate(w))
                 for d in range(3)] for s in range(53)]
    H = [[53,0,0]]
    for s in range(1,53):
        m = 17 + (s in (1,52)) - (s in (t,53-t))
        d = (s in (1,t)) - (s in (52,53-t))
        a,b = 53-m+3*d, 53-m-3*d
        assert a%2 == b%2 == 0
        H.append([m,a//2,b//2])
    return H

def rank(matrix):
    pivots = {}
    for row in matrix:
        for i in range(len(row)):
            a = row[i]
            if not a:
                continue
            if i not in pivots:
                pivots[i] = row
                break
            v = pivots[i]
            row = [v[i]*x-a*y for x,y in zip(row,v)]
            c = gcd(*row)
            if c > 1:
                row = [x//c for x in row]
    return len(pivots)

def matrix(H):
    rows = []
    for k in range(1,53):
        row = [0]*104
        for s,(m,a,b) in enumerate(H[1:],1):
            j = s*k%53-1
            row[j] = m-b-53
            row[52+j] = a-b
        rows.append(row)
    return rows

# Low coefficient first. Phi_52(T) = Phi_26(T^2).
phi = {1:[-1,1],2:[1,1],4:[1,0,1],13:[1]*13,
       26:[(-1)**i for i in range(13)],
       52:[0 if i%2 else (-1)**(i//2) for i in range(25)]}

def nonzero(v,p):
    v = v[:]
    while len(v) >= len(p):
        a = v.pop()
        for j,c in enumerate(p[:-1],1-len(p)):
            v[j] -= a*c
    return any(v)

def test(t,expected):
    H = profile(t)
    assert all(sum(trip)==53 and min(trip)>=0 for trip in H)
    assert list(map(sum,zip(*H))) == [17**2+2*18**2, 2*17*18+18**2, 2*17*18+18**2]
    assert all([m,b,a] == H[-s] and (a-b)%3 == 0 for s,(m,a,b) in enumerate(H))
    M = [H[s][0]-53 for s in G]
    D = [(H[s][1]-H[s][2])//3 for s in G]
    active = [d for d,p in phi.items() if nonzero(M,p) or nonzero(D,p)]
    r = rank(matrix(H))
    print(t, 'rank', r, 'nonzero orders', active)
    assert r == sum(len(phi[d])-1 for d in active)
    assert expected is None or expected == r

if __name__ == '__main__':
    for t,r in [(2,52),(4,49),(23,40),('word',None)]:
        test(t,r)

def cyc(u,v):
    return [sum(u[t]*v[(s-t)%53] for t in range(53)) for s in range(53)]

def quartic():
    chi = [0]*53
    for j,s in enumerate(G):
        chi[s] = (-1)**j
    assert cyc(chi,chi) == [52]+[-1]*52
    for b,B in [(1,6),(-1,-6),(3,102),(-3,66)]:
        d = [0]*53
        for j,s in enumerate(G):
            d[s] = (1,b,-1,-b)[j%4]
        c = cyc(d,d)
        assert all(c[s] == c[1 if chi[s]==1 else 2] for s in G)
        assert (c[1]+c[2])%2 == 0
        assert -3*(c[1]-c[2]) == 2*B
        A = -3*(c[0]-(c[1]+c[2])//2)
        assert 2*A == 159*(1+b*b)
        print('quartic',1,b,'square coefficients',A,B)
    assert 36**2 < 53*25
    assert (5*795+66*36)*65**2 > 5*(36*65-36)**2
    assert 53**2-4*53 == 53*7**2
    assert next(e for e in range(1,53) if pow(7,e,53)==1) == 26
    for w,want in [(17,1172),(18,1022)]:
        for eps in (1,-1):
            m = [min(abs(y) for y in range(x-w,w-x+1,2)
                     if (y-eps*2*(x-w*pow(53,-1,7)))%7==0)
                 for x in range(2)]
            lower = (53-w)*m[0]**2+w*m[1]**2
            assert lower == want and lower > w*(53-w)
        print('weight',w,'energy lower bound',lower,'actual',w*(53-w))

if __name__ == '__main__':
    quartic()
