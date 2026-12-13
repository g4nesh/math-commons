from math import comb
from itertools import product,combinations
def test(n):
    result=[]
    for a,b in product(range(comb(n,2)+1),range(comb(n,3)+1)):
        x=a-2*comb(n,2)
        y=b-3*comb(n,3)-x*(n-2)
        if all(0<=n*comb(n-1,j-1)+x*comb(n-2,j-2)+y*comb(n-3,j-3)<=comb(n,j) for j in range(4,n+1)):
            result.append((a,b))
    return result
assert test(7)==[] and test(6)==[(15,10)] and test(5)==[(8,2),(9,4),(10,5),(10,6)]
# Cubic six-variable control from the five-cycle triangulation of RP2.
faces=[{5,i,(i+1)%5} for i in range(5)]+[set(range(5))-{i,(i+2)%5} for i in range(5)]
def values(F):
    return [k-comb(k,2)+sum(t<=set(S) for t in F) for k in range(7) for S in combinations(range(6),k)]
assert set(values(faces))=={0,1}
assert set(values(faces[:-1]))!={0,1}
print("Jump profiles and six-label positive and damaged controls passed")
