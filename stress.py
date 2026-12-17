"""Floating stress tests on open transfers. The bounds in the note are analytic."""
import numpy as np
from scipy.linalg import expm
from functools import reduce
from itertools import product
rng=np.random.default_rng(174)

def tp(*A):return reduce(np.kron,A)
def res(v):
    a,b,c,d=v
    return abs((a+b)**2-(c+d)**2)-abs(a-b)**2-abs(c-d)**2

X=np.array([[0,1],[1,0]],complex)
Y=np.array([[0,-1j],[1j,0]])
Z=np.diag([1.,-1.])
I=np.eye(2)
def stress(n,extra,b):
    edges=[(i,i+1) for i in range(n-1)]+([(0,2)] if extra else [])
    w=np.array([2]+[1]*(len(edges)-1))
    M=2*sum(w)
    H=np.zeros((2**n,2**n),dtype=complex)
    for (i,j),a in zip(edges,w):
        for c,P in [(b,I),(1,X),(b,Y),(-1,Z)]:
            L=[I]*n
            L[i]=L[j]=P
            H+=a*c*tp(*L)/2
    J=tp(*([Y]*n))
    q=2*abs(b)
    t=q/(256*M**2)
    T=expm(-t*H)
    for k in range(4):
        error=rng.normal(size=H.shape)+1j*rng.normal(size=H.shape)
        A=T+(t*q/512/np.linalg.norm(error,2))*error
        R=A@J@A.T@J
        d=2**(n-2)
        D=np.einsum('ijlj->il',R.reshape(4,d,4,d))/d
        l=np.linalg.eigvals(D)
        for i in range(1,4):
            assert res(l[[0,i]+[j for j in range(1,4) if j!=i]])>5*t*q
for n,c,b in product((3,4,5),(False,True),[-.99,-.8,-.1,.1,.8,.99]):
    stress(n,c,b)
print('144 complex perturbations at the error cutoff; all 432 tested pairings violate (6)')
