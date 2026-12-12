"""Test the shared-color energy identity, its parity constraints and the bounds."""
from pathlib import Path
import runpy

DATA=runpy.run_path(str(Path(__file__).with_name("shared-color-sum.py")))["DATA"]


def need(ok):
    if not ok:
        raise ArithmeticError("shared-color energy")


def control(p,a,f,g):
    h=(p+1)//3
    E=[a>>i&1 for i in range(p)]
    X=[0 if E[i] else 1 if f>>i&1 else 2 for i in range(p)]
    Y=[0 if E[i] else 1 if g>>i&1 else 2 for i in range(p)]
    need(all(sorted(x.count(i) for i in range(3))==[h-1,h,h] for x in (X,Y)))
    W=[(1 if x==1 else -1) if x==y and x else 0 for x,y in zip(X,Y)]
    delta=[(1 if x==1 else -1) if x!=y else 0 for x,y in zip(X,Y)]
    C=list(map(abs,W))
    e,c,s,d=sum(E),sum(C),sum(map(abs,delta)),sum(delta)
    need(c*s and c+s+e==p and d*d==s%2)
    def cross(x,y):
        return [sum(x[i]*y[(i+j)%p] for i in range(p)) for j in range(p)]
    def sym_skew(x):
        need(all((v-x[-j])%2==0 for j,v in enumerate(x)))
        return ([(v+x[-j])//2 for j,v in enumerate(x)],
                [(v-x[-j])//2 for j,v in enumerate(x)])
    T,D=sym_skew(cross(E,delta))
    U,V=sym_skew(cross(W,delta))
    need(not any(sym_skew(cross(E,W))[1]))
    B=cross(delta,delta)
    ee,cc,ww=cross(E,E),cross(C,C),cross(W,W)
    def direct(x,j):
        counts=[0,0,0]
        for i in range(p):
            counts[(x[(i+j)%p]-x[i])%3]+=1
        return counts
    for j in range(p):
        x,y=direct(X,j),direct(Y,j)
        need(x[0]-y[0]==2*U[j] and x[1]-x[2]==3*D[j]==y[2]-y[1])
        need((T[j]-ee[j]-e)%2==(V[j]-cc[j]-c)%2==0)
        need((U[j]-D[j])%2==(B[j]+T[j]+V[j]+s)%2==0)
    need(cross(T,V)==cross(U,D))
    energy=cost=0
    for j in range(1,p//2+1):
        energy+=3*D[j]**2+U[j]**2
        cost+=3*T[j]**2+V[j]**2+B[j]**2
    residual=[3*ee[j]+ww[j]+B[j]-4*h*(j==0)-(2*e-h-1) for j in range(p)]
    error=sum(v*b for v,b in zip(residual,B))
    need(any(residual))
    need(energy%4==0 and 2*(energy+cost)==4*h*s-s*s+(2*e-h-1)*d*d+error)
    need(cost>=(p//2+e if s%2 else s+4))
    print(p,e,s,energy,cost,error)


def bounds(p):
    h=(p+1)//3
    # Lower bounds on extra agreements, before using switch parity.
    least=10 if p==53 else 7
    for e in (h-1,h):
        for parity in (0,1):
            if parity and e==h-1:
                continue
            if p==53 and e==h and not parity:
                continue
            values=[]
            for s in range(1,p-e-least+1):
                if s%2!=parity or p-e-s==8:
                    continue
                cost=p//2+e if parity else s+4
                upper=(4*h*s-s*s+(2*e-h-1)*parity)//2-cost
                energy=4*(upper//4)
                values.append((energy,2*((energy-2)//6),s))
            print(p,e,parity,max(values))


if __name__=="__main__":
    for args in DATA:
        control(*args)
    for p in (53,59):
        bounds(p)
