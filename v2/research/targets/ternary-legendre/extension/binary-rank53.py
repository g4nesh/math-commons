"""Independent binary extension to power-relations53.py."""
from pathlib import Path
import runpy
base=runpy.run_path(str(Path(__file__).with_name('power-relations53.py')))
G=base['G']
J=(1<<53)-1
Q=sum(1<<s for s in G[::2])
def reduce_row(row):
    x=0
    for j in range(1,53):
        if row[j-1]%2:
            x^=1<<j
        if row[j+51]%2:
            x^=((Q<<j)&J)^(Q>>(53-j))
    return x^J if x&1 else x
def checked(H):
    x=[reduce_row(r) for r in base['matrix'](H)]
    piv={}
    for k in range(1,53):
        v=x[k-1]
        assert x[(-2*k)%53-1]==sum(((v>>s)&1)<<(2*s%53) for s in G)
        while v and v.bit_length() in piv:
            v^=piv[v.bit_length()]
        if v:
            piv[v.bit_length()]=v
    b=[H[s][0]-17 for s in G[:26]]
    d=[(H[s][1]-H[s][2])//3 for s in G[:26]]
    B=sum(b[::2])
    u=sum(d[::4])-sum(d[2::4])
    v=sum(d[1::4])-sum(d[3::4])
    if B%2:
        e=3
    elif (u-v)%4:
        e=2
    else:
        e=((B+u)//2)%2
    if any((d[j]-d[j+13])%2 for j in range(13)):
        f=4
    elif len({z%2 for z in d})>1:
        f=3
    elif all(z%2 for z in d):
        h=x[0]
        r=h^x[pow(-2,13,53)-1]
        if h==x[pow(-2,4,53)-1]:
            f=0
        elif r==x[pow(-2,2,53)-1]^x[pow(-2,15,53)-1]:
            f=1
        else:
            f=2
    else:
        return None
    assert len(piv)==e+12*f
    return len(piv),e,f

for t in (2,4,23,'word'):
    print(t,checked(base['profile'](t)))

def formal(b,d):
    assert sum(b)==0 and len(b)==len(d)==26
    H=[[53,0,0] for _ in range(53)]
    for s,z,w in zip(G,b+b,d+[-x for x in d]):
        assert (z+w)%2==0
        H[s]=[17+z,(36-z+3*w)//2,(36-z-3*w)//2]
    assert list(map(sum,zip(*H)))==[937,936,936]
    return H

for t in (None,13,1):
    b=[(-1)**i for i in range(26)]
    d=[(1,1,-1,-1)[i%4] for i in range(26)]
    if t:
        b[0]+=2
        b[t]-=2
    print('all odd',t,checked(formal(b,d)))
for t in (1,2):
    H=base['profile'](4)
    b=[H[s][0]-17 for s in G[:26]]
    d=[(H[s][1]-H[s][2])//3 for s in G[:26]]
    d[0]+=2
    if t==1:
        d[1]+=2
    print('even square count',t,checked(formal(b,d)))
