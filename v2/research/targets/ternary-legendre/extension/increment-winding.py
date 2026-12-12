"""Exact checks for increment-winding.md. Standard Python 3, no inputs."""
from itertools import product

if not __debug__:
    raise SystemExit("Enable assertions for this checker")


def sign(x):
    return (x + 1) % 3 - 1


def dual(A, B, P, Q):
    """Build and verify integer potentials for all blocks, or detect failure."""
    alphabet = (-1, 0, 1)
    V = dict.fromkeys(product(alphabet, repeat=len(B) - 1), 0)
    edges = []
    for b in product(alphabet, repeat=len(B)):
        sums = [sign(sum(b[:j])) for j in range(1, len(b) + 1)]
        g = A + sum(c for c, z in zip(B, sums) if z == 0) - P*b[0] - Q*sums[1]
        edges.append((b[:-1], b[1:], g))
    for _ in range(len(V) - 1):
        old = V.copy()
        for p, q, g in edges:
            V[q] = min(V[q], old[p] + g)
        if V == old:
            break
    gap = min(g + V[p] - V[q] for p, q, g in edges)
    if len(B) == 5 and gap == 0:
        # Keep precisely the tight edges with a return path of tight edges.
        tight = [(p,q) for p,q,g in edges if g + V[p] == V[q]]
        reach = {p:{p} for p in V}
        for p,q in tight:
            reach[p].add(q)
        for k in V:
            for p in V:
                if k in reach[p]:
                    reach[p].update(reach[k])
        words = {''.join('0+-'[a] for a in p + q[-1:])
                 for p,q in tight if p in reach[q]}
        assert {w for w in words if '-' in w} == {
            '-++-+', '++-++', '+-++-', '-00++', '0-00+', '00-00', '+00-0', '++00-'}
    return gap


def local():
    for a, b, c in product((-1, 0, 1), repeat=3):
        assert (sign(a+b) == 0) == ((a == b == 0) or a*b == -1)
        assert (sign(a+b+c) == 0) == ((a == b == c) or len({a,b,c}) == 3)
        assert sign(a+b) == a+b - 3*(a == b == 1) + 3*(a == b == -1)
        assert (sign(a+b) == -1) == ((a == b == 1) or {a,b} == {-1,0})
        for x in (0, 1):
            assert (a == b == c == x) == (
                (b == x) - (a != x == b) - (b == x != c) + (a != x == b != c))
    for A, B, P, Q in [(9, (-3,-8,2), 11, 0), (30, (-30,-18,24,-3,3), 34, -20)]:
        assert dual(A,B,P,Q) == 0 and dual(A-1,B,P,Q) < 0
        print("Certified", 3**len(B), "blocks, caught reduced constant")


def counts(w, t):
    edges = [(w[(i+t) % len(w)] - a) % 3 for i,a in enumerate(w)]
    return tuple(edges.count(d) for d in (0,1,2))


def total(X, Y, t):
    return tuple(a+b for a,b in zip(counts(X,t), counts(Y,t)))


def test(X, Y):
    n = len(X)
    h = (n+1)//3
    Z = 2*h-2
    assert len(Y) == n == 3*h-1
    for t in range(1,n):
        assert total(X,Y,t) == (Z,2*h,2*h)
        if any(j*t % n == 0 for j in (2,3)):
            continue
        for s in (-1,1):
            W = [[s*o*sign(w[(i+t)%n]-w[i]) for i in range(n)]
                 for w,o in ((X,1),(Y,-1))]
            d,e = [sum(s*sign(X[(i+j*t)%n]-X[i]) for i in range(n))//3
                   for j in (1,2)]
            for j in range(1,n):
                _,f,g = counts(X,j*t%n)
                assert (f-g) % 3 == 0
                zeros = 0
                for row in W:
                    window = [sign(sum(row[(i+k*t)%n] for k in range(j))) for i in range(n)]
                    zeros += window.count(0)
                    assert sum(window) == s*(f-g)
                assert zeros == (Z if j*t % n else 2*n)
            r = opp = m = p = u = v = H = 0
            for w,row in zip((X,Y), W):
                triples = [(a,row[(i+t)%n],row[(i+2*t)%n]) for i,a in enumerate(row)]
                U = sum({a,b} == {0,-1} for a,b,_ in triples)
                V = sum(a == b == -1 for a,b,_ in triples)
                assert counts(w,2*t)[0] == n-4*d-e-2*(U+V)
                r += sum(a == 0 != b for a,b,_ in triples)
                opp += sum(a*b == -1 for a,b,_ in triples)
                m += row.count(-1)
                p += sum(a != 1 == b for a,b,_ in triples)
                u += U
                v += V
                H += sum(a != b != c and b in (0,1) for a,b,c in triples)
                H += sum(a == b == c == -1 or len({a,b,c}) == 3 for a,b,c in triples)
            assert r == opp == 2*m-u-2*v and 2*p == 3*r-u
            assert H == 11*m-4*h-6*u-10*v
            assert m == 2*h-3*d and e == 2*h-4*d-u-v
            assert max(abs(4*d+e), abs(3*d-2*e)) <= 2*h and 11*abs(d) <= 6*h
            if all(j*t%n for j in (4,5)):
                assert abs(17*d-10*e) <= 11*h-2 and 57*abs(d) <= 31*h-2


def main():
    local()
    for A,B in (("00121","00121"),("00012221","01021012")):
        test(list(map(int,A)), list(map(int,B)))
    X,Y = [list(map(int,w)) for w in ("01112012202","02221021101")]
    for i,j in product(range(11),repeat=2):
        test(X[i:]+X[:i],Y[j:]+Y[:j])
    X[0] = 1
    failure = next((t,total(X,Y,t)) for t in range(1,11) if total(X,Y,t) != (6,8,8))
    assert failure == (1,(7,6,9))
    print("Pair controls at 5, 8, 11 passed. First negative failure", failure)
    for h in (18,20):
        d = (31*h-2)//57
        E = [e for e in range(-d,d+1) if abs(4*d+e) <= 2*h and abs(17*d-10*e) <= 11*h-2]
        assert d == h//2 and E == [-4,-3,-2,-1,0]
        print("Period",3*h-1,"bound",d,"at positive limit, doubled lag candidates",E)


if __name__ == "__main__":
    main()
