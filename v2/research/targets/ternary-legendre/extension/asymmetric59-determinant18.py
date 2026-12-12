"""Check sample CRT norms by integer determinants in the real cyclotomic field."""
from argparse import ArgumentParser
from pathlib import Path
import json
import runpy
import numpy as np

HERE = Path(__file__).resolve().parent
RUN = runpy.run_path(str(HERE/"asymmetric59-run18.py"))
ARITH = runpy.run_path(str(HERE/"asymmetric59-norm.py"))
need = RUN["require"]


def traces():
    # P_j(x+x^-1)=x^j+x^-j. The factor x+x^-1=-1 corresponds to order three.
    p = [[2],[0,1]]
    for j in range(2,89):
        a = [0]+p[-1]
        for k,c in enumerate(p[-2]):
            a[k] -= c
        p.append(a)
    v = p[59].copy()
    v[0] += 1
    for j in range(59,0,-1):
        v[j-1] -= v[j]
    need(v[0]==0 and v[-1]==1,"trace quotient")
    return v[1:],p


def reduce_poly(a,modulus):
    n = len(modulus)-1
    result = list(a)+[0]*max(0,n-len(a))
    while len(result)>n:
        c = result.pop()
        if c:
            for j in range(n):
                result[len(result)-n+j] -= c*modulus[j]
    return result


def determinant(rows):
    previous = sign = 1
    n = len(rows)
    for i in range(n-1):
        if not rows[i][i]:
            pos = next((j for j in range(i+1,n) if rows[j][i]),None)
            if pos is None:
                return 0
            rows[i],rows[pos] = rows[pos],rows[i]
            sign = -sign
        pivot = rows[i][i]
        for j in range(i+1,n):
            row = rows[j]
            c = row[i]
            for k in range(i+1,n):
                value,rem = divmod(row[k]*pivot-c*rows[i][k],previous)
                need(rem==0,"nonexact division")
                row[k] = value
        previous = pivot
    return sign*rows[-1][-1]


def norm(pos,colors,neg,modulus,p):
    powers = [(3*i+59*c)%177 for i,c in zip(pos,colors)]
    value = [80-len(powers)]+[0]*88
    for i,u in enumerate(powers):
        for j,v in enumerate(powers[:i]):
            d = abs(u-v)
            sign = 1 if ((neg>>i)^(neg>>j))&1 else -1
            for k,c in enumerate(p[min(d,177-d)]):
                value[k] += sign*c
    row = reduce_poly(value,modulus)
    rows = []
    for _ in range(58):
        rows.append(row)
        row = reduce_poly([0]+row,modulus)
    return determinant(rows)


def verify(work):
    front,_ = RUN["load"](work)
    modulus,p = traces()
    counts = [0,0,0]
    for item in front:
        pos,colors = ARITH["support"](*item["planes"])
        # The all-positive orientation is an independent arithmetic test,
        # whether or not it permits a physical completion.
        tests = [0,item["signs"][0],item["signs"][-1]]
        signs = np.array([[1-2*((n>>i)&1) for i in range(18)] for n in tests],dtype=np.int64)
        values = ARITH["integer_norms"](pos,colors,signs)
        for t,(neg,value) in enumerate(zip(tests,values)):
            exact = norm(pos,colors,neg,modulus,p)
            need(exact==value,"norm disagreement")
            if t:
                need(value>0 and RUN["W"]["OLD"]["divisor"](value) is None,"ineligible input")
            counts[0 if value<0 else 1 if value==0 else 2] += 1
    need(sum(counts)==228,"sample count")
    print("signed determinants",counts)


if __name__=="__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("work",type=Path)
    verify(parser.parse_args().work)
