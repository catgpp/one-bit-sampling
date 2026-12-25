"""Recover the free coordinates and each variance polynomial from the stopping law.

The sampler, linear elimination and design variance below use no D/H templates.
Only the final comparisons name the variables and evaluate the printed rows.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import permutations, product, combinations_with_replacement
import json


def require(cond, what):
    if not cond:
        raise ValueError(str(what))


def sample(r):
    n = r + 2
    tau = 4*r+1
    space = [(3,-1,-2),(2,3,-2,-3)]+[(2,3,4,-3,-4)]*r
    orders = list(permutations(range(n))) if r <= 3 else None
    for P in product(*space):
        if orders:
            hist = Counter()
            for order in orders:
                c = 0
                L = [0]*n
                for j in order:
                    L[j] = P[j]
                    c += abs(P[j])
                    if c > tau:
                        break
                hist[tuple(L)] += 1
        else:
            # At r=6 the first r costs cannot cross the quota. The last
            # label is uniform and is a sufficient path index here.
            hist = Counter()
            total = sum(map(abs,P))
            for i,v in enumerate(P):
                L = P if total-abs(v) <= tau else P[:i]+(0,)+P[i+1:]
                hist[L] += 1
        yield P,hist


def literal(L,i):
    return int(L[i] > 0 and min(L) >= 0)


def find_free(histories):
    possible, pinned, witness = set(), set(), set()
    for P,hist in histories:
        for L in hist:
            if L == P:
                continue
            require(L.count(0)==1,'two omissions')
            omitted = L.index(0)
            if P[omitted] < 0:
                # A miss added at the omitted position kills every other
                # reward. This certifies the coordinatewise upper bound.
                require(all(min(T)<0 for T in hist if T!=L),'miss completion')
                witness.add(L)
            for i in range(2):
                if literal(L,i):
                    possible.add((L,i))
                    if P not in hist:
                        pinned.add((L,i))
    require(all(L in witness for _,h in histories for L in h if 0 in L),'missing witness')
    return possible-pinned


def polynomial(P,hist,free):
    """Eliminate the full output by the mean constraint. Return M times
    variance as a polynomial with constant (), linear (d,), quadratic (d,d')."""
    result = Counter()
    n,paths = len(P),sum(hist.values())
    for i in range(2):
        mean = F(sum(count*literal(L,i) for L,count in hist.items()),paths)
        full = Counter()
        linear = {}
        for L,count in hist.items():
            if (L,i) in free:
                require(P in hist,'no full support')
                linear[L] = {(L,i):-1}
                full[(L,i)] += F(count,hist[P])
        if full:
            linear[P] = full
        centered = Counter()
        for L,count in hist.items():
            value = literal(L,i)
            terms = linear.get(L,{})
            require(value + sum(min(x,0) for x in terms.values()) >= 0,'box below')
            require(value + sum(max(x,0) for x in terms.values()) <= 2,'box above')
            mass = F(n*count,paths)
            result[()] += mass*(value-mean)**2
            for d,x in terms.items():
                centered[d] += count*x
                result[(d,)] += 2*mass*(value-mean)*x
            for d,e in combinations_with_replacement(sorted(terms),2):
                result[(d,e)] += mass*terms[d]*terms[e]*(1 if d==e else 2)
        require(not any(centered.values()),'biased')
    return {k:v for k,v in result.items() if v}


def printed_table(r):
    """Build the competing coefficient dictionary directly from Table 1 and the tail."""
    B,p,q,d = F(r+1,r+2),F(r+2,r+1),F(r,r-1),F(r+1,r)
    names,rows = {},{}
    def put(P,base,*coeffs):
        v = {():base*B}
        for name,lin,quad in coeffs:
            if lin:
                v[(name,)] = lin
            v[(name,name)] = quad
        require(P not in rows,'duplicate row')
        rows[P] = v
    for j in range(r):
        x,y = 'x'+str(j),'y'+str(j)
        def rec(a,b,c):
            return (a,b)+(4,)*j+(c,)+(4,)*(r-j-1)
        names[(rec(3,0,3),0)] = x
        names[(rec(0,3,3),1)] = y
        put(rec(3,2,3),1,(x,0,p))
        put(rec(3,3,3),2,(x,0,q),(y,0,q))
        put(rec(3,-2,3),1,(x,-2,p))
        put(rec(3,-3,3),1,(x,-2,q))
        for m in (-1,-2):
            put(rec(m,3,3),1,(y,-2,p))
        for m in (-3,-4):
            put(rec(3,3,m),2)
    tail = (4,)*r
    names[((0,2)+tail,1)] = 'z'
    put((3,2)+tail,2,('z',0,d))
    put((3,3)+tail,2)
    for P in ((-1,3),(-2,3),(3,-2),(3,-3)):
        put(P+tail,1)
    put((-1,2)+tail,1,('z',-2,p))
    put((-2,2)+tail,1,('z',-2,d))
    return names,rows


def alphabet(histories, names, r):
    """One representative per equality pattern with a marked zero, on each axis."""
    def patterns(xs):
        if len(xs)==r:
            yield xs
            return
        for i in range(max(xs,default=0)+2):
            yield from patterns(xs+(i,))

    # Each tuple in a fibre contains the affine outputs for one record.
    fibres = defaultdict(set)
    for P,hist in histories:
        for L in hist:
            parts = []
            for i in range(2):
                if L==P:
                    terms = tuple((names[T,i],F(c,hist[P])) for T,c in hist.items()
                                  if (T,i) in names)
                else:
                    terms = ((names[L,i],-1),) if (L,i) in names else ()
                parts.append((literal(L,i),terms))
            fibres[tuple(sorted(t for t in L if t))].add(tuple(parts))
    # Reinsert the fixed outputs of populations with a sure full sample.
    # Discard singleton fibres only after forming all output sets.
    for P,hist in sample(r):
        if len(hist)==1 and P in hist:
            fibres[tuple(sorted(P))].add(tuple((literal(P,i),()) for i in range(2)))
    relevant = [group for group in fibres.values() if len(group)>1]
    checked = 0
    for s,t,z in product(patterns(()),patterns(()),(0,1)):
        d = {axis+str(i):1-F(x,r) for axis,row in [('x',s),('y',t)]
             for i,x in enumerate(row)}
        d['z'] = z
        def evaluate(v):
            return tuple(base+sum(c*d[h] for h,c in terms) for base,terms in v)
        observed = max(len(set(map(evaluate,group))) for group in relevant)
        D0 = 1+len(set(s))+len(set(t))-int(0 in s and 0 in t)
        require(observed==max(D0,len(set(zip(s,t)))),('alphabet',r,s,t,z))
        checked += 1
    return checked


def weight(P):
    # Six ordinary labels in row-major order. Unlisted weights are one.
    if all(x==4 for x in P[2:]):
        return 1
    j = next(i for i,x in enumerate(P[2:]) if x!=4)
    row,col = divmod(j,3)
    scale = 128 if row*col else 1
    if P[j+2]!=3:
        return 1
    if P[0]<0:
        return scale*(8,F(1,2),F(1,8))[col]
    if P[1]<0:
        return scale*(8,F(1,2))[row]
    return scale


def run(r):
    n = r+2
    counts = Counter()
    active_inputs = []
    for P,hist in sample(r):
        counts['populations'] += 1
        counts['orders' if r<=3 else 'last_label_cases'] += sum(hist.values())
        counts['below_or_at_quota'] += int(sum(map(abs,P)) <= 4*r+1)
        counts['full_possible'] += int(P in hist)
        counts['full_certain'] += int(len(hist)==1 and P in hist)
        if len(hist)>1 or P not in hist:
            active_inputs.append((P,hist))
        # A singleton full record is fixed by unbiasedness with variance zero.
    free = find_free(active_inputs)
    names,expected = printed_table(r)
    require(set(names)==free, ('free coordinates',r))
    counts['free_coordinates'] = len(free)
    if r<=3:
        counts['alphabet_tests'] = alphabet(active_inputs,names,r)
    actual = {}
    for P,hist in active_inputs:
        poly = polynomial(P,hist,free)
        if poly:
            actual[P] = {tuple(names[d] for d in k):v for k,v in poly.items()}
    require(actual==expected,('variance polynomial',r))
    counts['nonzero_polynomials'] = len(actual)
    require(len(actual)==8*r+8,'active populations')
    if r==6:
        total = Counter()
        for P,poly in actual.items():
            for d,value in poly.items():
                total[d] += weight(P)*value
        risk = total[()]
        for d in sorted(names.values()):
            x = -F(total[(d,)],2*total[d,d])
            require(0<x<1,'optimum')
            risk -= x*x*total[d,d]
            if d=='z':
                require(x==F(42,73),'z')
        require(risk==F(2421992976893,2547450048),'normalization')
        counts['grid5_S_infty'] = str(risk)
    return dict(counts)


if __name__=='__main__':
    print(json.dumps({r:run(r) for r in (2,3,6)},indent=2))
