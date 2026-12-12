"""An exact cyclotomic norm test using an augmented trace pairing."""
from itertools import product
from math import gcd, isqrt
from flint import fmpq, fmpq_mat, fmpz, fmpz_mat


def need(ok):
    if not ok:
        raise ArithmeticError("cyclotomic norm")


def integral(M):
    Z=fmpz_mat([[int(t) for t in row] for row in M.tolist()])
    need(M==Z)
    return Z


def reduce_form(G):
    # LLL selects coordinates only. Check the integral change of basis.
    K,U=G.lll(transform=True,rep="gram",gram="exact",delta=0.999)
    need(abs(U.det())==1 and K==U*G*U.transpose())
    return K,U


def lattice(h,n,r):
    p=len(h)
    s=(p+1)//3
    mass=sum(h)
    need(p in (53,59) and n>1 and mass>0 and (mass-s*s)%p==0)
    need(pow(r,p,n)==1 and gcd(r-1,n)==1)
    need(sum(t*pow(r,i,n) for i,t in enumerate(h))%n==0)
    C=fmpz_mat([[h[(j-i)%p] for j in range(p)] for i in range(p)])
    need(C==C.transpose() and C.det()==mass*n*n)
    inv=C.inv()
    T=fmpq_mat(p,p)
    T[0,0]=1
    for i in range(1,p):
        for j in range(1,p):
            T[i,j]=p*inv[i-1,j-1]-fmpq(1,mass)
    # Coordinates are t, x_0,...,x_{p-2}. Require x(1)=s*t mod p, x(r)=0 mod n.
    B=fmpz_mat(p,p)
    B[0,0]=p
    for j in range(p-1):
        B[j+1,1]=n if not j else -pow(r,j,n)
        if j:
            B[j+1,1+j]=1
        B[j+1,0]=(int(B[j+1,1])+(j!=0))*pow(s,-1,p)%p
    B=B.lll()
    need(abs(B.det())==p*n)
    for t,*row in B.tolist():
        need((sum(row)-s*t)%p==0)
        need(sum(v*pow(r,j,n) for j,v in enumerate(row))%n==0)
    G=integral(B*T*B.transpose()/p)
    need(G.det()==1 and G==G.transpose())
    K,U=reduce_form(G)
    B=U*B
    # Alternate short dual and primal bases for a smaller enumeration tree.
    J=fmpz_mat([[int(i+j==p-1) for j in range(p)] for i in range(p)])
    for _ in range(3):
        _,L=reduce_form(J*integral(K.inv())*J)
        W=J*integral(L.inv()).transpose()*J
        need(abs(W.det())==1)
        K,U=reduce_form(W*K*W.transpose())
        B=U*W*B
    need(p*K==B*T*B.transpose() and abs(B.det())==p*n)
    return K,B


def units(G):
    # Integer-only completion of squares. Pivot i has leading minor d[i+1].
    m=G.nrows()
    T=[[int(v) for v in row] for row in G.tolist()]
    d=[1]
    for i in range(m):
        p=T[i][i]
        need(p>0)
        for j in range(i+1,m):
            for k in range(j,m):
                T[j][k],r=divmod(T[j][k]*p-T[i][k]*T[i][j],d[-1])
                need(not r)
        d.append(p)
    need(d[-1]==1)
    x=[0]*m
    def search(i,t):
        if i<0:
            if t==0:
                v=fmpz_mat([x])
                need((v*G*v.transpose())[0,0]==1)
                yield tuple(x)
            return
        b=sum(T[i][j]*x[j] for j in range(i+1,m))
        p=d[i+1]
        a=t*d[i]
        w=isqrt(a)
        for j in range(-((w+b)//p),(w-b)//p+1):
            x[i]=j
            q,r=divmod(a-(b+p*j)**2,p)
            need(not r and q>=0)
            yield from search(i-1,q)
    return list(search(m-1,1))


def roots(h,n,factors):
    p=len(h)
    choices=[]
    m=1
    for q in factors:
        need(q>1 and q%p==1 and gcd(q,m)==1 and fmpz(q).is_prime())
        for j in range(2,q):
            z=pow(j,(q-1)//p,q)
            if z!=1:
                break
        need(z!=1 and pow(z,p,q)==1)
        vals=[pow(z,i,q) for i in range(p)]
        candidates=[vals[k] for k in range(1,p)
                    if sum(t*vals[i*k%p] for i,t in enumerate(h))%q==0]
        need(len(candidates)==2 and candidates[0]*candidates[1]%q==1)
        if m==1:
            # Invert the entire tuple if necessary.
            candidates=candidates[:1]
        choices.append(candidates)
        m*=q
    need(m==n)
    for pick in product(*choices):
        yield sum(t*(n//q)*pow(n//q,-1,q) for q,t in zip(factors,pick))%n


def excludes(h,n,factors,verbose=False):
    count=0
    for r in roots(h,n,factors):
        G,_=lattice(h,n,r)
        found=units(G)
        count+=1
        if verbose:
            print("choice",count,"unit vectors",len(found),flush=True)
        if found:
            return False
    need(count==1<<(len(factors)-1))
    return True


def controls():
    for p in (53,59):
        # The norm of a+zeta for a=s-1, with its signed shifts.
        a=(p+1)//3-1
        h=[a*a+1,a]+[0]*(p-3)+[a]
        n=(a**p+1)//(a+1)
        G,B=lattice(h,n,-a)
        actual={tuple((fmpz_mat([u])*B).tolist()[0]) for u in units(G)}
        expected=set()
        for i in range(p):
            for t in (-1,1):
                row=[0]*p
                row[i]=a*t
                row[(i+1)%p]=t
                expected.add((t,)+tuple(v-row[-1] for v in row[:-1]))
        need(actual==expected and len(actual)==2*p)
        print("control",p,len(actual))


if __name__=="__main__":
    controls()
