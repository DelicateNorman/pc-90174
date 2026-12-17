from itertools import product
from fractions import Fraction as Q
import numpy as np

def trace(n,E,b,t):
    Z=np.eye(2**n,dtype=object)
    for u,v in E:
        G=np.eye(2**n,dtype=object)
        for i in range(2**n):
            if (i>>u ^ i>>v)&1==0:
                G[i,i]-=b*t
                G[i,i^(1<<u)^(1<<v)]=t
        Z=G@Z
    return Z.trace()

def loops(n,E,b,t,check_parity):
    total=Q(0)
    for moves in product(range(3),repeat=len(E)):
        g=t*(1+b)/2
        h=t-g
        coeff=Q(1)
        adj={}
        def join(i,j,s):
            adj.setdefault(i,[]).append((j,s))
            adj.setdefault(j,[]).append((i,s))
        for step,((u,v),m) in enumerate(zip(E,moves)):
            coeff*=(1-g,h,g)[m]
            a=[i+n*step for i in range(n)]
            c=[i+n*((step+1)%len(E)) for i in range(n)]
            for i in range(n):
                if m==0 or i not in (u,v):
                    join(a[i],c[i],0)
            if m==1:
                join(a[u],a[v],0)
                join(c[u],c[v],0)
            elif m==2:
                join(a[u],c[v],1)
                join(a[v],c[u],1)
        seen={}
        for i in adj:
            if i not in seen:
                coeff*=2
                seen[i]=0
                stack=[i]
                while stack:
                    k=stack.pop()
                    for j,w in adj[k]:
                        y=seen[k]^w
                        if j not in seen:
                            seen[j]=y
                            stack.append(j)
                        elif seen[j]!=y and check_parity:
                            coeff=0
        total+=coeff
    return total
for b in [-1,Q(-1,2),0,Q(1,2),1]:
 for E in [[(0,1),(1,2)],[(0,1),(1,2),(2,0)]]:
    n=3
    T=E+E[::-1]
    t=Q(1,5)
    direct=trace(n,T,b,t)
    l=loops(n,T,b,t,True)
    raw=loops(n,T,b,t,False)
    assert l==direct
    print(b,len(E),l,'excess without parity',raw-l)
