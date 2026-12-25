"""Hand proof verifier. No clustering search. Standalone Python stdlib."""
from fractions import Fraction as Q
from itertools import combinations
import json


def check(test,key):
    if not test:
        raise ArithmeticError(key)


def one(lim):
    # (level list, individual weights in order 00,01,02,10,11,12,
    #  positive-center intervals in hundredths). 0 is the fixed origin.
    if not lim:
        x=([Q(89,369),Q(88,123)], [Q(w,35) for w in (738,738,738,123,15744,15744)],[(70,73)])
        y=([Q(61,341),Q(47,82),Q(173,208)], [Q(w,35) for w in (682,82,52,682,10496,6656)],[(55,60),(80,86)])
        delta=Q(1,10)
    else:
        x=([Q(1,9),Q(2,3)],list(map(Q,(18,18,18,3,384,384))),[(64,69)])
        y=([Q(1,17),Q(1,2),Q(4,5)],[Q(17),Q(2),Q(5,4),Q(17),Q(256),Q(160)],[(47,53),(77,83)])
        delta=Q(9,80)
    change=[]
    merges=[]
    escape=[]
    Z=Q()
    for axis,(z,w,limits) in enumerate((x,y)):
        I=[(Q(0),Q(0))]+[(Q(a,100),Q(b,100)) for a,b in limits]
        idx=[i//3 if axis==0 else i%3 for i in range(6)]
        mass=[sum(w[i] for i in range(6) if idx[i]==j) for j in range(len(z))]
        Z+=mass[0]*z[0]**2
        for i,j in combinations(range(len(z)),2):
            merges.append(mass[i]*mass[j]*(z[i]-z[j])**2/(mass[i]+mass[j]))
        for j in range(1,len(z)):
            a,b=I[j]
            check(a<z[j]<b,'box')
            escape.append(mass[j]*min(z[j]-a,b-z[j])**2)
        for i,h in enumerate(idx):
            u=z[h]
            old=max(abs(v-u) for v in I[h])
            for j,(a,b) in enumerate(I):
                if j==h:
                    continue
                alt=max(a-u,u-b,0)
                change.append((w[i]*(alt**2-old**2),axis,i,h,j))
    check(min(merges)>Z+delta and min(escape)>delta,'nearest assignment structure')
    change.sort()
    check(len(change)==18 and change[0][1:]==(1,2,2,1),'only 02.y can move')
    check(0<change[0][0]<delta<change[1][0],'no other affordable deviation')
    # Merge label 02's last-axis coordinate into the middle group.
    z,w,_=y
    D=w[1]+w[4]
    C=w[2]
    mean=(C*z[2]+D*z[1])/(C+D)
    E=C*D/(C+D)*(z[2]-z[1])**2
    check(E<delta,'strict competitor')
    check(E==(Q(1161,10370) if lim else Q(3584007,36261056)),'exact result')
    check(Z==(Q(40,51) if lim else Q(7232854,1468005)),'relaxed')
    return dict(relaxed=Z,slack=delta,merge_min=min(merges),escape_min=min(escape),
                deviations=[dict(axis='st'[a],tag=str(i//3)+str(i%3),source=h,
                                 to=j,lower_bound=b) for b,a,i,h,j in change],
                min_other_deviation=change[1][0],t_new=mean,true=Z+E,gap=E)


if __name__=='__main__':
    print(json.dumps(dict(r6=one(False),replication_limit=one(True)),indent=2,default=str))
