"""An integer certificate for the directed transition estimate."""
from fractions import Fraction as F
from math import comb

SCALE = 10**6
Q = (396000, -572340, 253006, -145821, 108545, -70838, 58121, -43851,
     34154, -28815, 21490, -18124, 13945, -10569, 8509, -5769, 4331,
     -2861, 1594, -1012, 323)
V = (0, 644349, -649624, 442271, -355696, 274909, -209761, 169152,
     -126474, 99038, -74558, 53978, -40414, 26993, -18570, 11835,
     -6459, 3809, -1399, 326, -139)


def need(ok,why):
    if not ok:
        raise ValueError(why)


def add(a,b):
    n = max(len(a),len(b))
    return [x+y for x,y in zip(a+[0]*(n-len(a)),b+[0]*(n-len(b)))]


def scale(a,n):
    return [x*n for x in a]


def mul(a,b):
    c = [0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            c[i+j] += x*y
    return c


def series(seq,first,second):
    # T_j(cos t) = cos jt, U_{j-1}(cos t) sin t = sin jt.
    a,b = first,second
    value = [0]
    for c in seq:
        value = add(value,scale(a,c))
        a,b = b,add([0]+scale(b,2),scale(a,-1))
    return value


def positive(a,level=0):
    """Return the number of intervals certified by coefficient dominance."""
    if a[0]>sum(abs(x) for x in a[1:]):
        return 1
    need(level<32 and a[0]>0,"positivity test")
    degree = len(a)-1
    leaves = 0
    for sign in (-1,1):
        # On each half substitute (x+sign)/2 and multiply by 2^degree.
        child = [0]*len(a)
        for j,c in enumerate(a):
            for i in range(j+1):
                child[i] += (c<<(degree-j))*comb(j,i)*sign**(j-i)
        leaves += positive(child,level+1)
    return leaves


def verify():
    need(len(Q)==len(V)==21 and V[0]==0,"coefficient lengths")
    q = series(Q,[1],[0,1])
    v = series(V,[0],[1])
    sq = mul([1,0,-1],mul(v,v))
    B = add(mul([2,1],q),mul([1,0,-1],v))
    print("positive subintervals",positive(q),positive(add(scale(mul(q,q),3),scale(sq,-1))),
          positive(add(B,[-4*SCALE//5,SCALE])))
    # Q is the cosine expansion. The average at order d uses multiples of d.
    means = {d:F(sum(Q[::d]),SCALE) for d in range(5,24,2) if d%3}
    need(max(means.values())==F(99,250),"average")
    print("maximum weight average",max(means.values()))
    # Compute twice the scaled cosine coefficients of D and sine coefficients of b.
    D = [4*c for c in Q]+[0]
    b = [0]*len(D)
    for j,(x,y) in enumerate(zip(Q,V)):
        # D=(2-cos t)Q-sin(t)V, b=sin(t)Q-cos(t)V.
        D[j+1] += -x+y
        D[abs(j-1)] += -x-y
        b[j+1] += x-y
        if j!=1:
            b[abs(j-1)] += (1 if j==0 else -1)*(x+y)
    need(b[0]==0,"zero sine term")
    need(series(D,[1],[0,1])==scale(add(scale(q,4),scale(B,-1)),2),"D identity")
    need(series(b,[0],[1])==scale(add(q,[0]+scale(v,-1)),2),"b identity")
    need(sum(D)==2*sum(Q),"D at phase zero")
    loss = sum(max(2*abs(b[j]),abs(D[j])-2*SCALE*(j==1)) for j in range(1,len(b)))
    cost = F(7,5)+F(loss-D[0]+sum(D),4*SCALE)
    gap = F(13,15)-2*max(means.values())
    print("loss sum",F(loss,4*SCALE),"D constant",F(D[0],2*SCALE),
          "D at zero",F(sum(D),2*SCALE),"cost",cost,"gap",gap)
    need(cost<F(23,5) and gap==F(28,375),"transition cost")
    need(62*gap>F(23,5) and 38*gap>F(23,10)+F(4,9),"thresholds")


if __name__=="__main__":
    verify()
