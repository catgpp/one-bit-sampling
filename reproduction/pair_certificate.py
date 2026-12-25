"""Standalone exact audit. Only Python 3.10+ standard library required.
python -B -O -X utf8 pair_certificate.py
No third-party script is imported. Canonical results are printed as JSON.
"""
from fractions import Fraction as F
from itertools import combinations, product
import json


def require(ok, label):
    if not ok:
        raise ValueError(label)


def grid(K):
    if K==5:
        u,w=[8,F(1,2)],[8,F(1,2),F(1,8)]
    elif K==7:
        u,w=[1,F(101,100)],[1,F(31,30),F(16,15),F(11,10)]
    else:
        raise ValueError(K)
    for i,j in product(range(2),range(len(w))):
        c=F(128 if K==5 and i*j else 1)
        yield (f'{i}{j}',1,c,c,c*u[i],c*u[i],c*w[j])


def anchors(K):
    k,c=(F(57,25),F(21,100)) if K==5 else (F(11,5),F(46,100))
    N=10**7
    delta=F(1,2000)
    B=2*k*k/(k+4)
    V=(k+B)/(k+B+2)
    H,G=k/(1+k),k/(2+k)
    a=[V-delta,V-delta/2] if K==5 else [H-delta,H]
    b=[G] if K==5 else [G-delta,G]
    o=F(1)
    yield ('A',N,o,o,k,k,k)
    yield ('B',int(N*c),k,o,o,o,k)
    yield ('E',1,o,o,k,k,o)
    if K==5:
        yield ('F',1,k,B-delta,o,o,k)
    for i,j in product(range(2),range(len(b))):
        yield (f'anchor{i}{j}',N*N,2*a[i]/(1-a[i])-k,k,o,o,k*(1-b[j])/(2*b[j]))


def moments(rows,limit):
    r=sum(row[1] for row in rows)
    p,q=(F(1),F(1)) if limit else (F(r+2,r+1),F(r,r-1))
    beta=F(1) if limit else F(r+1,r+2)
    # Limit convention: divide S by the replication factor, not by r.
    # The common O(1) tail disappears. The two constant rows per tag stay.
    f=F() if limit else 10*beta-4/(2*F(r+1,r)+p)
    X,Y=[],[]
    for tag,n,a,b,m,l,w in rows:
        A=p*(a+m)+q*(b+l)
        B=q*b+2*p*w
        s,t=1-(m+l)/A,1-2*w/B
        require(0<s<1 and 0<t<1 and n>0,tag)
        X.append((n*A,s))
        Y.append((n*B,t))
        f+=n*(beta*(a+2*b+m+l+2*w+4)-(m+l)**2/A-4*w*w/B)
    require(f>0,'positive risk')
    return X,Y,f


def groups(n,pair):
    g=[(i,) for i in range(n)]
    if pair is not None:
        i,j=pair
        g[i]=pair
        del g[j]
    return g


def ordered(data,pair,K):
    # Group the specified pair before sorting. Keep within-pair scatter.
    def mean(g):
        return sum(data[i][0]*data[i][1] for i in g)/sum(data[i][0] for i in g)
    G=sorted(groups(len(data),pair),key=mean)
    ans={}
    for bits in product((0,1),repeat=len(G)-1):
        if sum(bits)+1>K-1:
            continue
        cells=[G[0]]
        for b,g in zip(bits,G[1:]):
            if b:
                cells.append(g)
            else:
                cells[-1]+=g
        for zero in (0,1):
            z=[None]*len(data)
            for j,g in enumerate(cells):
                v=F(0) if zero and not j else mean(g)
                for i in g:
                    z[i]=v
            key=(len(cells),zero)
            cost=sum(w*(m-u)**2 for (w,m),u in zip(data,z))
            option=cost,tuple(z)
            if key not in ans or option<ans[key]:
                ans[key]=option
    return ans


def blocks(n):
    # Unrestricted set partitions for an independent second calculation.
    if not n:
        yield ()
    else:
        bit=1<<(n-1)
        for part in blocks(n-1):
            yield part+(bit,)
            for i,v in enumerate(part):
                yield part[:i]+(v|bit,)+part[i+1:]


def unordered(data,pairs,K):
    n=len(data)
    subsets={}
    for mask in range(1,1<<n):
        entries=[v for i,v in enumerate(data) if mask>>i&1]
        mass=sum(w for w,x in entries)
        gain=sum(w*x for w,x in entries)**2/mass
        subsets[mask]=(sum(w*x*x for w,x in entries)-gain,gain)
    result={p:{} for p in pairs}
    work=0
    for part in blocks(n):
        work+=1
        if len(part)>K-1:
            continue
        applies=[None]
        for mask in part:
            applies.extend(combinations([i for i in range(n) if mask>>i&1],2))
        free=sum(subsets[m][0] for m in part)
        zero=free+min(subsets[m][1] for m in part)
        for p in applies:
            table=result[p]
            for flag,value in enumerate((free,zero)):
                key=(len(part),flag)
                if key not in table or value<table[key]:
                    table[key]=value
    return result,work


def legal(j,k,K):
    return 1+j[0]+k[0]-j[1]*k[1]<=K


def exact(rows,K,limit=False):
    n=len(rows)
    require(n==K+1,'this certificate specializes to K+1 types')
    pairs=[None]+list(combinations(range(n),2))
    X,Y,f=moments(rows,limit)
    Q,count=unordered(X,pairs,K)
    R,count2=unordered(Y,pairs,K)
    require(count==count2,'Bell count')
    ans={}
    for pair in pairs:
        L=ordered(X,pair,K)
        U=ordered(Y,pair,K)
        cost,s,t=min((l+u,s,t) for j,(l,s) in L.items() for k,(u,t) in U.items() if legal(j,k,K))
        reference=min(l+u for j,l in Q[pair].items() for k,u in R[pair].items() if legal(j,k,K))
        require(cost==reference,('sorted and unordered disagree',pair))
        d=len({(1,1)}|{(x,0) for x in s}|{(0,y) for y in t})
        J=len(set(zip(s,t)))
        require(d<=K and (pair is None or (J<=K and all(g[pair[0]]==g[pair[1]] for g in (s,t)))),'budget')
        require(cost==sum(w*(x-y)**2 for col,g in ((X,s),(Y,t)) for (w,x),y in zip(col,g)),'cost')
        ans[pair]=dict(excess=cost,D=d,J=J,s=s,t=t)
    best=min(pairs[1:],key=lambda j:ans[j]['excess'])
    def label(p):
        return '/'.join(rows[i][0] for i in p)
    gap=ans[best]['excess']-ans[None]['excess']
    require(gap>0 and ans[None]['J']==K+1,'strict gap')
    return dict(K=K,rows=rows,limit=limit,r_base=sum(i[1] for i in rows),
                partitions_per_axis=count,forced_pairs=len(pairs)-1,
                unrestricted_min=f,relaxed=ans[None],joint=ans[best],
                minimizing_pairs=[label(p) for p in pairs[1:] if ans[p]['excess']==ans[best]['excess']],
                gap=gap,gap_decimal=float(gap),
                ratio=gap/(f+ans[None]['excess']),percent=float(100*gap/(f+ans[None]['excess'])),
                pair_penalties={label(p):ans[p]['excess']-ans[None]['excess'] for p in pairs[1:]})


def roots():
    def psi(x):
        return x*(x-2)
    def xy(k,K):
        b=2*k*k/(k+4)
        return ((1+k)*(k+b)/(k+b+2) if K==5 else k),k*(1+2*k)/(k+2)
    def h(k,K):
        x,y=xy(k,K)
        return psi(x)*psi(y)-1
    res={}
    for K in (5,6):
        a,b=(F('2.27'),F('2.28')) if K==5 else (F('2.19'),F('2.20'))
        require(h(a,K)<0<h(b,K) and min(xy(a,K))>2,'monotone root interval')
        for _ in range(100):
            k=(a+b)/2
            if h(k,K)>0:
                b=k
            else:
                a=k
        scale=10**18
        lo=int(a*scale)
        a,b=F(lo,scale),F(lo+1,scale)
        require(h(a,K)<0<h(b,K),'rational signs')
        # At the root the c interval collapses. Bound 2L/(ell psi(U))-1.
        low=2*(1+2*a)/((1+a)*psi(xy(b,K)[1]))-1
        high=2*(1+2*b)/((1+b)*psi(xy(a,K)[1]))-1
        require(F(1,10)<low<high<F(6,10),'frequency limit')
        res[K]=dict(lo=a,hi=b,signs=[-1,1],cut=f'{lo//scale}.{lo%scale:018d}',
                    frequency_interval=[low,high])
    k=F('2.28')
    d=2*k*k/(k+2)-1
    alt=psi(k)*psi(d*(1+2*k)/(d+2))
    require(alt==F(15424357486041,32868722265625)<1,'alternate orientation')
    return res


def run():
    out={'roots':roots()}
    for k in (5,7):
        out[f'grid{k}']=exact(list(grid(k)),k)
    X,Y,_=moments(list(grid(7)),False)
    zero=min(w*x*x for w,x in X+Y)
    cols=min(a*b*(x-y)**2/(a+b) for (a,x),(b,y) in combinations(Y,2) if x!=y)
    require(zero==F(190969,355950) and cols==F(10206,157332725),'K7 lower bounds')
    out['grid7']['zero_min']=zero
    out['grid7']['distinct_column_min']=cols
    for k in (5,6):
        for limit in (False,True):
            out[f'large{k}'+('_limit' if limit else '')]=exact(list(anchors(k)),k,limit)
    out['grid5_limit']=exact(list(grid(5)),5,True)
    require(out['grid5']['gap']==F(3584007,36261056),'small five')
    require(out['grid7']['gap']==F(21,1194007),'small seven')
    return out


if __name__=='__main__':
    print(json.dumps(run(),indent=2,default=str,ensure_ascii=False))
