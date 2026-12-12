"""Shared-color controls with exact skew and equality of correlations modulo two."""
from pathlib import Path
import runpy

literal = runpy.run_path(str(Path(__file__).with_name("common-color-parity.py")))["literal"]

# Period, shared zero mask, first and second masks of digit one.
DATA = [
    (29,47624192,469764579,19482371),
    (29,77148768,151274775,304252935),
    (53,98316857999360,1020915908507395,7887966488234467),
    (59,148255399145235840,126382275771897971,301823077386289699),
]


def need(ok):
    if not ok:
        raise ArithmeticError("congruence control")


def test(p,E,F,G):
    h = (p+1)//3
    sites = [i for i in range(p) if E>>i&1]
    e = len(sites)
    need(F!=G and not E&(F|G) and 0<(E|F|G)<1<<p)
    def word(f):
        x = [0 if i in sites else 1 if f>>i&1 else 2 for i in range(p)]
        need(sorted(x.count(i) for i in range(3))==[h-1,h,h])
        return x
    x,y = word(F),word(G)
    sx,d = literal(x)
    sy,d2 = literal(y)
    need(sx==sy and d==d2)
    w = [(int(a==1)-int(a==2)) if a==b else 0 for a,b in zip(x,y)]
    z = [sum(w[(i+j)%p] for i in sites) for j in range(p)]
    need(z[0]==0 and z[1:]==z[:0:-1] and any(w))
    need(d==sum((v%2)<<j for j,v in enumerate(z)))
    t = sum(w)
    half = sum(z[1:p//2+1])
    need(abs(t)<=1 and e*t==2*half and half%2==0)
    if t:
        need(e%4==0)
    else:
        need(sum(i*v for i,v in enumerate(w))%p==0)
    if e%4 and e==h:
        need(x.count(1)!=y.count(1))
    # A failed physical lag distinguishes these controls from witnesses.
    bad = 0
    for j in range(1,p):
        counts = [0,0,0]
        for a in x,y:
            for i in range(p):
                counts[(a[(i+j)%p]-a[i])%3] += 1
        need(counts[1]==counts[2])
        bad += counts!=[2*h-2,2*h,2*h]
    need(bad)
    print(p,e,w.count(1),w.count(-1),t,half,bad)


if __name__=="__main__":
    for args in DATA:
        test(*args)
