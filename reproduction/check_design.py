"""Design-level checks for the manuscript. Python 3.10+, no dependencies.
Each permutation is processed by the original stopping rule. The draw
counts are measured directly, without a formula for last-label probabilities.
"""
from fractions import Fraction as F
from itertools import product, permutations
from collections import Counter, defaultdict
from math import factorial
import json


def check(ok, *context):
    if not ok:
        raise ValueError(context)


def event(record):
    return tuple(int(i in record and min(record.values()) > 0) for i in range(2))


def records(r):
    M = r + 2
    orders = list(permutations(range(M)))
    for P in product((3,-1,-2), (2,3,-2,-3), *[(2,3,4,-3,-4)]*r):
        hist = Counter()
        for order in orders:
            amount = 0
            seen = []
            for i in order:
                amount += abs(P[i])
                seen.append(i)
                if amount > 4*r+1:
                    break
            hist[tuple(sorted(seen))] += 1
        yield P, hist


def design(r, samples, x, y, z, weighted=False):
    M = r + 2
    norm = factorial(M)
    Z = (F(0), F(0))
    outputs = defaultdict(set)
    check_records = {}
    total = F()
    active = 0
    weight_sum = 0
    for P, hist in samples:
        wt = 2 if weighted and P == (3,3,3,4) else 1
        weight_sum += wt
        full = tuple(range(M))
        nfull = hist.get(full, 0)
        mult = [0,0]
        literal = [0,0]
        mom = [F(0),F(0)]
        mom2 = [F(0),F(0)]
        def add(key, n, f, v):
            check(all(0 <= a <= 2 for a in v), P, 'cap', v)
            L = tuple((i,P[i]) for i in key)
            check(check_records.setdefault(L, v) == v, 'unobserved label used')
            outputs[tuple(sorted(P[i] for i in key))].add(v)
            for t in range(2):
                literal[t] += n*f[t]
                mom[t] += n*v[t]
                mom2[t] += n*v[t]**2
        for key,n in hist.items():
            if key == full:
                continue
            check(len(key) == M-1, 'more than one omission')
            observed = {i:P[i] for i in key}
            f = event(observed)
            D = tuple(sorted(observed.values()))
            delta = Z
            if D == (3,3)+(4,)*(r-1) and (0 not in key or 1 not in key):
                j, = [i-2 for i in key if i >= 2 and P[i] == 3]
                delta = (x[j],F(0)) if 1 not in key else (F(0),y[j])
            if D == (2,)+(4,)*r:
                delta = F(0),z
            add(key,n,f,tuple(a-b for a,b in zip(f,delta)))
            for t in range(2):
                mult[t] += n*delta[t]
        if nfull:
            f = event(dict(enumerate(P)))
            add(full,nfull,f,tuple(f[i]+F(mult[i],nfull) for i in range(2)))
        check(mom == literal,'unbiased',P)
        var = sum(F(mom2[i],norm)-F(mom[i],norm)**2 for i in range(2))
        if any(v not in (0,norm) for v in literal):
            active += 1
        else:
            check(var == 0,'inactive',P)
        total += wt * var
    d = len({(1,1)} | {(1-a,0) for a in x} | {(0,1-b) for b in y})
    J = len(set(zip(x,y)))
    actual = max(map(len,outputs.values()))
    check(actual == max(d,J) and active == 8*r+8, 'alphabet/active')
    return actual, total / weight_sum, active


def fixed_case(data):
    weights = [F(i,3) for i in (26,20,20,14)]
    def opts(a,b):
        u,v,h = 2/a,2/b,4/(a+b)
        return [(F(1),F(1)), (F(1),v), (u,F(1)), (h,h), (u,v)]
    best = {}
    for x, y in product(opts(*weights[:2]), opts(*weights[2:])):
        k, R, _ = design(2,data,x,y,F(6,13),True)
        S = F(51,2)-F(12,13)+sum(a*t*t-4*t for a,t in zip(weights,x+y))
        check(R == S/(4*301), 'single doubled population')
        for budget in range(k,6):
            best[budget] = min(best.get(budget,R),R)
    check([best[j] for j in range(2,6)] == [F(2749,93912),F(32127,1748552),
          F(462057,25199720),F(20073,1095640)], 'four unit frontier')
    return best


def run():
    out = {}
    for r in (2,3):
        data = list(records(r))
        check(len(data)==12*5**r,'population count')
        p,q,d = F(r+2,r+1),F(r,r-1),F(r+1,r)
        A,B,C = 2*p+2*q,2*p+q,p+2*d
        base = (11*r+10)*F(r+1,r+2)-4*r/A-4*r/B-4/C
        penalty = r*(A-2)**2/A+r*(B-2)**2/B
        risks = {}
        for budget,(x,y,S) in {2:(F(1),F(1),base+penalty),3:(2/A,2/B,base)}.items():
            k,R,a = design(r,data,[x]*r,[y]*r,2/C)
            check(k==budget and R==S/((r+2)*len(data)), 'equal weights', r)
            risks[k]=R
        # Several different axis patterns, including a zero on just one axis.
        for case in range(4):
            x = [F((j+case)%3,2) for j in range(r)]
            y = [F((j+2*case)%4,3) for j in range(r)]
            z = F(case,3)
            k,R,_ = design(r,data,x,y,z)
            val=(11*r+10)*F(r+1,r+2)+C*z*z-4*z
            val+=sum(A*s*s-4*s for s in x)+sum(B*t*t-4*t for t in y)
            check(R==val/((r+2)*len(data)), 'mixed axes')
        out[r] = dict(populations=len(data),paths=len(data)*factorial(r+2),
                      active=a,uniform=risks,mixed_tables=4)
        if r == 2:
            out[r]['doubled'] = fixed_case(data)
    return out


if __name__ == '__main__':
    print(json.dumps(run(),indent=2,default=str))
