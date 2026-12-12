"""Conjugates of Fourier powers. All examples are single test words."""
from math import comb
from pathlib import Path
import runpy

Field=runpy.run_path(str(Path(__file__).with_name("color-ratio-multipliers.py")))["Field"]
R=1115565495788559
rho=R^Field(53).mul(R,R)


def need(ok):
    if not ok:
        raise ArithmeticError("power conjugates")


def quartic():
    k=Field(53)
    need(k.power(R,4)==R^1 and k.power(rho,2)==rho^1)
    subfield={0}|{k.power(R,i) for i in range(15)}
    need(len(subfield)==16 and all(k.power(x,16)==x for x in subfield))
    good=[]
    for h in subfield:
        D=h^k.star(h)
        d=D^k.J if D.bit_count()%2 else D
        need(all((d>>j&1)==(d>>(53-j)&1) for j in range(1,27)))
        if not d or d.bit_count()%4:
            continue
        need(d==k.J^1 and k.degree(h)==4 and k.power(h,5)==k.power(k.star(h),5))
        good.append(h)
    need(len(good)==4)
    print("quartic residues after parity",sorted(good))


def profile(p,a,b):
    need(a&b==0 and a.bit_count()==p//3 and b.bit_count()==p//3+1 and (a|b)<1<<p)
    dig=[0 if a>>j&1 else 1 if b>>j&1 else 2 for j in range(p)]
    def lag(s):
        z=[(dig[(j+s)%p]-x)%3 for j,x in enumerate(dig)]
        return tuple(z.count(i) for i in range(3))
    return [lag(s) for s in range(p)]


def polynomial(H):
    # The sum of the t-th powers at the nonprincipal frequencies equals
    # p times the constant coefficient of C^t less the principal power 1.
    p=len(H)
    C=[(u-w,v-w) for u,v,w in H]
    acc=[(1,0)]+[(0,0)]*(p-1)
    sums=[0]
    coeff=[1]
    for t in range(1,p):
        x=[0]*p
        y=[0]*p
        for i,(a,b) in enumerate(acc):
            for j,(c,d) in enumerate(C):
                x[(i+j)%p]+=a*c-b*d
                y[(i+j)%p]+=a*d+b*c-b*d
        need(y[0]==0)
        sums.append(p*x[0]-1)
        acc=list(zip(x,y))
        z=-sum(coeff[t-i]*sums[i] for i in range(1,t+1))
        need(z%t==0)
        coeff.append(z//t)
    return coeff[::-1]


def residues(H,r):
    # Evaluate the directed lag counts at all nontrivial frequencies.
    p=len(H)
    k=Field(p)
    need(k.power(r,2)==r^1)
    roots=[]
    for j in range(1,p):
        a=b=0
        for i,(m,n,h) in enumerate(H):
            a^=((m^h)&1)<<(i*j%p)
            b^=((n^h)&1)<<(i*j%p)
        roots.append(k.mul(1,a)^k.mul(r,b))
    poly=[1]
    for x in roots:
        out=[0]+poly
        for i,c in enumerate(poly):
            out[i]^=k.mul(c,x)
        poly=out
    need(poly==[x%2 for x in polynomial(H)])
    if p==53:
        for j in range(52):
            need(roots[pow(-2,j,p)-1]==k.power(roots[0],1<<j))
        if len(set(roots))==52:
            need(k.degree(roots[0])==52 and 0 not in roots)
            # The formal complementary polynomial F(108-T) satisfies
            # (F(108-T)-F(T))/2 = T F'(T) in characteristic two.
            f=polynomial(H)
            g=[(-1)**j*sum(comb(i,j)*108**(i-j)*f[i] for i in range(j,53))
               for j in range(53)]
            need(all((g[i]-f[i]-2*i*f[i])%4==0 for i in range(53)))
            need(any(poly[1::2]))
    return len(set(roots))


def check(p,a,b,expected,degree):
    H=profile(p,a,b)
    # Equality at two nonzero frequencies forces full invariance of C,
    # by cyclotomic irreducibility or Fourier inversion after conjugation.
    sym=[u for u in range(1,p) if all(H[i*u%p]==H[i] for i in range(p))]
    need((p-1)//len(sym)==expected)
    if p==53:
        need(residues(H,rho)==degree)
    else:
        need(len({m for m,n,h in H[1:]})>1)
        need(residues(H,156326468341437115)==degree)
    print("period",p,"exact",expected,"distinct residues",degree)


if __name__=="__main__":
    quartic()
    need(len({pow(-2,i,53) for i in range(52)})==52)
    for u in range(2,58):
        need(len({min(z,59-z) for z in (pow(u,i,59) for i in range(29))})==29)
    check(53,8884105727066633,108032937470128,52,52)
    check(53,8972014882652671,35115652873728,26,26)
    check(53,164928229633248,5673815014216454,52,4)
    check(59,383328242795553282,193092041558251832,58,58)
    check(59,575334852396581887,1124800396262400,29,29)
