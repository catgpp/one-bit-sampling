"""One population and an equal-weight comparison. No third-party packages.
Usage: python -B example.py [population size M]
"""
from fractions import Fraction as F
from itertools import permutations
from pathlib import Path
import json, sys

def four():
    cost = dict(A=3,B=3,C=3,D=4)
    literal, one = [], []
    for order in permutations(cost):
        sample, total = [], 0
        for name in order:
            sample.append(name)
            total += cost[name]
            if total > 9:
                break
        hit = tuple(int(x in sample) for x in "AB")
        literal.append(hit)
        # Proposition 2 forces both partial reports missing A or B to zero.
        # The full record uses compensation required by unbiasedness.
        one.append((2,2) if len(sample)==4 else ((1,1) if all(hit) else (0,0)))
    def stats(rows):
        for coord in zip(*rows):
            mean=F(sum(coord),len(coord))
            var=sum((x-mean)**2 for x in coord)/len(coord)
            yield mean,var
    for rows, expected in [(literal,F(3,16)), (one,F(11,16))]:
        if list(stats(rows))!=[(F(3,4),expected)]*2:
            raise ArithmeticError("Check the stopping rule and reports")
    return list(stats(literal))[0],list(stats(one))[0]

def risks(m):
    """Return R_2 and R_4, both averaged over active populations."""
    if m<4:
        raise ValueError("M must be at least 4")
    r=m-2
    p,q,d=1+F(1,r+1),1+F(1,r-1),1+F(1,r)
    x,y=2*p+2*q,2*p+q
    best=(11*r+10)*F(r+1,m)-4*r/x-4*r/y-4/(p+2*d)
    gap=r*((x-2)**2/x+(y-2)**2/y)
    norm=m*(8*r+8)
    return (best+gap)/norm,best/norm

def compare_to_enumeration():
    data=json.loads((Path(__file__).parent/'reproduction/check_design.json').read_text(encoding='utf-8-sig'))
    for key,rec in data.items():
        # The enumeration averages over ALL populations. Under equal weights S3=S4.
        a,b=risks(int(key)+2)
        for risk,k in [(a,'2'),(b,'3')]:
            if risk*rec['active']/rec['populations']!=F(rec['uniform'][k]):
                raise ArithmeticError((key,k))

if __name__=='__main__':
    direct, limited=four()
    print('24 orders, one population. Each coordinate:')
    for name,row in (('Literal',direct),('One bit',limited)):
        print(f'  {name}: mean {row[0]}, variance {row[1]}')
    compare_to_enumeration()
    print('Exact agreement with the stored full-space checks at M=4,5 after rescaling.')
    print('Equal weights across active populations. Both tables optimized:')
    for m in ([int(sys.argv[1])] if len(sys.argv)>1 else [4,5,12,102,1002]):
        a,b=risks(m)
        print(f'  M={m:4d}  R2={float(a):.6f}  R4={float(b):.6f}  '
              f'increase={float(100*(a-b)/b):.3f}%  absolute={float(a-b):.7f}')
