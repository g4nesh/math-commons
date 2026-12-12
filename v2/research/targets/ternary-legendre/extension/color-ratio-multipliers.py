"""Primitive color-ratio comparisons using ordinary binary polynomial arithmetic."""
from itertools import permutations


def need(ok):
    if not ok:
        raise ArithmeticError("projective comparison")


class Field:
    def __init__(self,p):
        self.p=p
        self.n=p//2
        self.J=(1<<p)-1
        need(len({pow(2,j,p) for j in range(p-1)})==p-1)

    def mul(self,a,b):
        c=0
        while b:
            c^=a<<((b&-b).bit_length()-1)
            b&=b-1
        c=(c&self.J)^(c>>self.p)
        return c^self.J if c>>(self.p-1) else c

    def power(self,a,j):
        v=1
        while j:
            if j&1:
                v=self.mul(v,a)
            a=self.mul(a,a)
            j>>=1
        return v

    def div(self,a,b):
        need(b!=0)
        return self.mul(a,self.power(b,(1<<(self.p-1))-2))

    def star(self,a):
        return self.power(a,1<<self.n)

    def norm(self,a):
        return self.mul(a,self.star(a))

    def degree(self,a):
        v=a
        for j in range(1,self.p):
            v=self.mul(v,v)
            if v==a:
                return j
        raise ArithmeticError("Frobenius orbit")

    def normalized(self,z):
        # Scale A,B so their winding mask has primitive value 1.
        a=self.power(self.div(1,z^self.star(z)),1<<(self.n-1))
        b=self.mul(a,z)
        return (a,b,a^b)

    def data(self,row):
        a,b,l=row
        need(a^b==l and a and b and l)
        d=self.mul(self.star(a),b)^self.mul(self.star(b),a)
        need(d==1)
        z=self.div(b,a)
        r,s,t=map(self.norm,row)
        R=r^s^self.mul(self.star(a),b)
        v=R^self.mul(R,R)
        need(r^s^t==1 and R^self.star(R)==1)
        need(v==self.mul(r,s)^self.mul(r,t)^self.mul(s,t))
        need(self.mul(r,self.mul(z,z))^z^s==0)
        # H=R+omega in K[omega]/(omega^2+omega+1).
        def product(x,y):
            a,b=x
            c,d=y
            return self.mul(a,c)^self.mul(b,d),self.mul(a,d)^self.mul(b,c)^self.mul(b,d)
        H=product((b,a),(self.star(a^b),self.star(a)))
        need(H==(R,1))
        H2=product(H,H)
        binary=product(product(H2,H2),H)[1]==0
        need(binary==(self.power(R,4)^R==1))
        return z,R,v,binary

    def test(self,z,expected,unitary=False):
        row=self.normalized(z)
        z,R,v,binary=self.data(row)
        n=self.n
        need(self.degree(z)==2*n and self.degree(R)==expected)
        need(self.degree(v)==expected//2 and v!=1 and binary==(expected==4))
        targets={}
        for perm in permutations(range(3)):
            reordered=tuple(row[i] for i in perm)
            w,S,_,_=self.data(reordered)
            odd=sum(x>y for i,x in enumerate(perm) for y in perm[i+1:])%2
            need(S==R^odd and w not in targets)
            targets[w]=odd
        invariant=[]
        same=[]
        for j in range(2*n):
            k=pow(2,j,self.p)
            image=tuple(self.power(x,1<<j) for x in row)
            w,S,t,_=self.data(image)
            if w in targets:
                same.append(k)
            if t==v:
                invariant.append(k)
                if S!=R:
                    image=(image[0],image[2],image[1])
                y,T,_,_=self.data(image)
                need(T==R)
                if expected==4 and k==16:
                    need(y==self.power(z,16) and y not in targets)
                    need(not set(map(self.norm,image)).intersection(map(self.norm,row)))
        larger=sorted({pow(i,2,self.p) for i in range(1,self.p)})
        need(sorted(invariant)==(larger if binary else [1,self.p-1]))
        need(same==([1,self.p-1] if unitary else [1]))
        print("sample",self.p,z,expected,"v stabilizer",len(invariant),"ratio stabilizer",same)

    def exceptional(self):
        # In the order-16 subfield choose R with R^4=R+1.
        base=self.power(19,((1<<52)-1)//15)
        candidates=[self.power(base,i) for i in range(15)]
        need(len(set(candidates))==15)
        R=next(v for v in candidates if self.power(v,4)^v==1)
        rho=R^self.power(R,2)
        need(self.power(rho,2)==rho^1 and self.star(rho)==rho)
        lam=self.div(R^rho,R^rho^1)
        t=self.mul(1^lam,2^self.star(2))
        z=self.div(rho^self.mul(1^rho,t),1^t)
        need(self.data(self.normalized(z))[1]==R)
        self.test(z,4)


def control(a,b,u,v):
    p=53
    k=Field(p)
    def primitive(a):
        return a^k.J if a>=(1<<52) else a
    def image(a,t,s=0):
        return sum(1<<((i*t+s)%p) for i in range(p) if a>>i&1)
    def check(e,f):
        need(0<e<=k.J and 0<f<=k.J and e.bit_count()==17 and f.bit_count()==18 and not e&f)
        l=k.J^e^f
        z,R,_,binary=k.data(tuple(map(primitive,(e,f,l))))
        need(binary and k.degree(z)==52)
        X=[0 if e>>i&1 else 1 if f>>i&1 else 2 for i in range(p)]
        triples=[]
        for j in range(1,p):
            row=[sum((X[(i+j)%p]-X[i])%3==d for i in range(p)) for d in range(3)]
            need([x%2 for x in row] in ([0,1,0],[0,0,1]))
            triples.append(row)
        return z,R,triples
    z,R,h=check(a,b)
    y,S,k2=check(u,v)
    need(R==S and all((i^j)%2==0 for r,t in zip(h,k2) for i,j in zip(r,t)))
    need(not any(image(a,t,s)==u for t in range(1,p) for s in range(p)))
    targets=set()
    row=(u,v,k.J^u^v)
    for i,j in permutations(range(3),2):
        targets.add(k.div(primitive(row[j]),primitive(row[i])))
    matches=[pow(2,j,p) for j in range(52) if k.power(z,1<<j) in targets]
    need(matches==[16] and y==k.power(z,16))
    scale=k.div(primitive(u),primitive(image(a,16)))
    need(k.norm(scale)==1 and R==1115565495788559)
    unit=scale if scale.bit_count()%2 else scale^k.J
    need(unit==7184882142485618)
    def apply(x):
        out=0
        for i in range(p):
            if unit>>i&1:
                out^=image(x,1,i)
        return out
    need(apply(image(a,16))==u and apply(image(b,16))==v and apply(image(unit,-1))==1)
    left={k.norm(primitive(x)) for x in (a,b,k.J^a^b)}
    right={k.norm(primitive(x)) for x in row}
    need(len(left)==len(right)==3 and not left.intersection(right))
    print("norm-one scale",unit,unit.bit_count())
    need([i+j for i,j in zip(h[0],k2[0])]==[44,34,28])
    print("balanced control",z,y,R,matches,h[0],k2[0])


if __name__=="__main__":
    for p in (53,59):
        k=Field(p)
        k.test(2,p-1,True)
        k.test(11,p-1)
        if p==53:
            k.exceptional()
    control(164928229633248,5673815014216454,1022279576474464,6828130085372049)
