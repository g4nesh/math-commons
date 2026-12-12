"""Test the principal class in an imaginary quadratic field of odd discriminant."""
from math import gcd


def need(test):
    if not test:
        raise ArithmeticError("quadratic norm lattice")


def shortest(d,n,r):
    # Lattice of (x,y) with x+y*r = 0 mod n and x = y mod 2.
    def dot(u,v):
        return u[0]*v[0]+d*u[1]*v[1]
    def norm2(u):
        return dot(u,u)
    need(d>0 and d%4==3 and n>0 and n%2==1 and gcd(n,d)==1)
    need((r*r+d)%n==0)
    u,v=(2*n,0),(-r if r%2 else -r-n,1)
    while True:
        if norm2(u)>norm2(v):
            u,v=v,u
        if 2*abs(dot(u,v))<=norm2(u):
            break
        m=(2*dot(u,v)+norm2(u))//(2*norm2(u))
        v=(v[0]-m*u[0],v[1]-m*u[1])
    need(abs(u[0]*v[1]-u[1]*v[0])==2*n)
    for x,y in (u,v):
        need((x+y*r)%n==0 and (x-y)%2==0)
    need(norm2(u)%(4*n)==0)
    return norm2(u)//(4*n)


if __name__=="__main__":
    for d in (59,159):
        need(shortest(d,4+d,-2)==1)
        need(shortest(d,5,1)>1)
    need(shortest(59,15,1)==1)
    print("positive and negative controls passed")
