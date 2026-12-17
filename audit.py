"""Independent exact checks from the Pauli matrices and small graph tests."""
import sympy as s
from itertools import product, combinations
from collections import Counter
X=s.Matrix([[0,1],[1,0]])
Y=s.Matrix([[0,-s.I],[s.I,0]])
Z=s.diag(1,-1)
P=[X,Y,Z]
def kron(*ops):return s.kronecker_product(*ops)
b,t=s.symbols("b t",real=True)
I=s.eye(2)
K=(b*s.eye(4)+kron(X,X)+b*kron(Y,Y)-kron(Z,Z))/2
R=(I-s.I*sum(P,s.zeros(2)))/2

def check(A):
    if isinstance(A,s.MatrixBase):
        for x in A:check(x)
    else:assert s.expand(A)==0,A

def tilde(T,n):
    J=kron(*([Y]*n))
    return J*T.T*J

def two():
    check(tilde(K,2)-K)
    check(R*R.H-I)
    S=kron(R,R)
    W=kron(I,X)*S
    check(W*K*W.H-(b*s.eye(4)-kron(X,X)-kron(Y,Y)-b*kron(Z,Z))/2)
    check(W*K*W.H*kron(I,Z)+W*K*W.H*kron(Z,I)
          -(kron(I,Z)+kron(Z,I))*W*K*W.H)
    # Derive the 6x6 commutator Gram from traces, without grouping strings.
    J=[kron(A,I) for A in P]+[kron(I,A) for A in P]
    C=[K*A-A*K for A in J]
    G=s.Matrix(6,6,lambda i,j:(C[i].H*C[j]).trace()/4)
    check(G-s.Matrix.vstack(s.Matrix.hstack(s.diag(1+b*b,2,1+b*b),s.diag(2*b,2,-2*b)),
                              s.Matrix.hstack(s.diag(2*b,2,-2*b),s.diag(1+b*b,2,1+b*b))))
    u,v=s.symbols('u v',real=True)
    plus=s.Matrix([0,1,1,0]);minus=s.Matrix([1,0,0,-1])
    T=s.eye(4)+(u-1)*plus*plus.T/2+(v-1)*minus*minus.T/2
    check(T.subs({u:1-t*(1+b),v:1+t*(1-b)})-(s.eye(4)-t*K))
    B=(S*T*S.H).applyfunc(s.expand)
    check(B-s.Matrix([[(v+u)/2,0,0,(v-u)/2],[0,1,0,0],[0,0,1,0],[(v-u)/2,0,0,(v+u)/2]]))
    print('Pauli rotations, both projectors, spin reversal and commutator Gram exact')
    tests=Counter()
    for i,j,m in product(range(-9,10),range(1,18),range(3)):
        # Linear steps and exponential steps with rational eigenvalues,
        # including both exact linear thresholds when positive definite.
        if m==2 and j!=1:continue
        q=s.Rational(i,10)
        if m==0:
            x,y=1-j*(1+q)/20,1+j*(1-q)/20
        if m==1:
            x,y=s.Rational(10,10+j)**(10+i),s.Rational(10+j,10)**(10-i)
        if m==2:
            h=2*abs(q)/(1+q*abs(q))
            x,y=1-h*(1+q),1+h*(1-q)
        if not 0<x<1<y:continue
        B0=B.subs({u:x,v:y})
        w=[B0[i,j]*B0[3-i,3-j] for i,j in [(0,0),(0,3),(1,1),(1,2)]]
        ok=bool(2*max(w)<=sum(w))
        assert ok==bool(x*y<=1 and x*x+y*y>=2)
        for g,h,k,l in [(x,1,y,1),(1,y,x,1),(x,y,1,1)]:
            D=[(g+h)**2,(g-h)**2,(k+l)**2,(k-l)**2]
            assert bool(2*max(D)<=sum(D))==(ok and g==x and h==y)
        if q<0 and m==1:assert not ok
        if q==0:assert ok
        tests[ok,2*max(w)==sum(w)]+=1
    print('criterion (pass, boundary)',{(bool(i),bool(j)):k for (i,j),k in tests.items()})
    d,e,f,g,h,j,k,l,z=s.symbols('d e f g h j k l z')
    B=s.Matrix([[d,0,0,e],[0,f,g,0],[0,h,j,0],[k,0,0,l]])
    check((z*s.eye(4)-B*tilde(B,2)).det()-((z-d*l-e*k)**2-4*d*l*e*k)*((z-f*j-g*h)**2-4*f*j*g*h))
    print('four-terminal characteristic polynomial exact')

def multi():
    n=3
    # Arbitrary operator and independent non-unitary local row / column maps.
    A=s.Matrix(8,8,lambda i,j: (7*i*i+3*i*j+5*j+1)%19+s.I*((j*i+i+j**2)%7))
    L=[s.Matrix([[1,k],[s.I,2]]) for k in [1,5,8]]
    D=[s.Matrix([[k,s.I],[1,1]]) for k in [3,4,2]]
    W=kron(*L);B=(W*A*kron(*D)).applyfunc(s.expand)
    a=s.prod(T.det() for T in L+D)
    def paired(M):
        return (M*tilde(M,n)).applyfunc(s.expand)
    def reduced(M):
        return s.Matrix(4,4,lambda i,j:sum(M[2*i+l,2*j+l] for l in [0,1])/2)
    G,F=paired(B),paired(A)
    check(G*W-a*W*F)
    V=kron(*L[:2])
    check(reduced(G)*V-a*V*reduced(F))
    check(tilde(reduced(F),2)-reduced(F))
    # Reject using adjoints: complex gauges are allowed.
    assert s.expand((B*B.H*W-a*W*A*A.H)[0,0])!=0
    print('complex input/output gauges and spectator trace exact; adjoint control rejected')
    def embed(i,j,H):
        def at(r,c):
            rb=[(r>>k)&1 for k in [2,1,0]]
            cb=[(c>>k)&1 for k in [2,1,0]]
            if rb[3-i-j]!=cb[3-i-j]:return 0
            return H[2*rb[i]+rb[j],2*cb[i]+cb[j]]
        return s.Matrix(8,8,at)
    cols=[]
    for i in range(3):
        for pauli in P:
            L=[I]*3
            L[i]=pauli
            cols.append(kron(*L))
    for weight in [0,1]:
        H=5*embed(0,1,K)+3*embed(1,2,K)+weight*embed(0,2,K)
        check(reduced(H)-5*K-(3+weight)*b*s.eye(4)/2)
        for q in [-1,-s.Rational(1,2),0,s.Rational(2,3),1]:
            H0=H.subs(b,q)
            mat=s.Matrix.hstack(*[(H0*T-T*H0).reshape(64,1) for T in cols])
            if abs(q)==1:assert mat.rank()<9
            else:assert mat.rank()==8+weight
    print('weighted path vs triangle: exact charge rank for 10 cases incl. both excluded endpoints')

if __name__=='__main__':
    two()
    multi()
