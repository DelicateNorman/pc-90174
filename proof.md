---
title: "Obstructions to two counting reductions for the augmented EPR Hamiltonian"
author: "Xinglang Zhang and Zhiqing Cui"
date: "17 December 2026"
---

### Result and scope

For [PC-90174](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90174) let
$$
 H=\sum_{ij\in E} w_{ij} K_{ij},\qquad
 K=\tfrac12(bI+XX+bYY-ZZ),\qquad 0<|b|<1 .
$$
Use positive weights, merging parallel edges. Let $W=\sum w_{ij}>0$,
$M=2W$ and $T=\exp(-tH)$, $t>0$, so $\|H\|\le M$.
We give two obstructions to approximating the **whole open transfer
matrix** $T$. One concerns the six-vertex approach of
[Chen and Liu, C.6–C.7](https://arxiv.org/pdf/2610.06724v2), the other
the nonnegative perfect-matching approach exemplified by
[Bravyi and Gosset](https://arxiv.org/pdf/1612.05602). We also give
an exact criterion for a single edge at arbitrary positive time.

In either class allow any operator $A$ for which $B=P A Q$ has the
specified form, with $P,Q$ **independent** products of invertible
complex one-qubit matrices. They may depend on $t$ without a condition
number bound. Their scalar factors absorb any nonzero normalization.
All errors below are $\epsilon=\|A-T\|$ in operator norm in the
original basis.

1. **Charge class.** $B$ commutes with $Z_{\rm tot}=\sum_i Z_i$.
   This includes arbitrary contractions of number-conserving gates
   with conserved internal wires, including closed ancillary wires.
   Reversing external bit conventions is allowed via $P,Q$.
   If the graph has a nonbipartite component, for every $t>0$,
   $$
       (2e^{tM}+\epsilon)\epsilon\ \ge\
                    t e^{-2tM}\gamma .                                      \tag{1}
   $$
   Here $\gamma>0$ is specified in Section 2.
2. **Matching class.** $B$ is the boundary signature of any
   nonnegatively weighted perfect-matching graph, not necessarily
   planar, of any size, with one dangling bit per row and column
   qubit. Let $w=\max w_{ij}$ and $q=|b|w$. Even on a bipartite graph,
   $$
       0<t\le q/(256 M^2)\quad\Longrightarrow\quad
       \epsilon>t q/512 .                                                   \tag{2}
   $$

Thus for a fixed graph, an $o(t)$ operator-norm approximation as $t\downarrow0$
from the **union** of the two classes exists **if and only if**
the graph is bipartite. Sufficiency follows from the bipartite rotation
in the [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/1924):
cycle $X,Y,Z$ to $Y,Z,X$, then apply $X$ on one color class. This
gives $(bI-XX-YY-bZZ)/2$, conserving number exactly. As in the proposal,
even a sweep of the corresponding linear factors gives $O(t^2)$ error
at fixed graph and nonnegative six-vertex weights satisfying the
triangle inequalities for small $t$.

The earlier odd-cycle argument in the proposal concerns individual
two-site factors and accumulated local errors. Here arbitrary regrouping
and cancellations are permitted within the open operator. This result
does not preclude algorithms for the closed trace alone, simulations
using different encodings or sums of networks, or any other BPP algorithm.
It is not a complexity lower bound.

### 1. Removing independent gauges

For $n$ qubits set
$$
 \widetilde A=Y^{\otimes n}A^{\mathsf T}Y^{\otimes n},
 \qquad R(A)=A\widetilde A.
$$
Use transpose, not adjoint. This norm-preserving operation reverses
products and on a single qubit is the adjugate. Hence
$$
 R(B)=c P R(A)P^{-1},\qquad
 c=\prod_i\det(P_i)\det(Q_i)\ne0 .                                          \tag{3}
$$
It negates every one-site Pauli and fixes $H$, so that
$$
 \|R(A)-e^{-2tH}\|\le(2e^{tM}+\epsilon)\epsilon.                            \tag{4}
$$
This follows by expanding about $T=\widetilde T$. Also
$\widetilde{R(A)}=R(A)$, a property preserved on taking any partial
trace since the on-site operation preserves trace.

### 2. The charge obstruction at every time

On any nonbipartite connected component $C$ define
$$
 d_0=\min_{i\in C}\sum_{j\sim i} w_{ij}^2,\qquad
 y^\dagger S y=\sum_{ij\in E(C)} w_{ij}^2 |y_i+y_j|^2,\qquad
 \gamma=\min\{(1-|b|)\sqrt{d_0},\sqrt{2\lambda_{\min}(S)}\}.
$$
The signless Laplacian $S$ is positive definite: a null vector would
alternate in sign, hence vanish on an odd cycle and by connectedness
everywhere.

Write $\|\cdot\|_2$ for the Hilbert--Schmidt norm with normalized trace.
For any one-body sum $J=\sum_{i\in C}(x_i X_i+y_i Y_i+z_i Z_i)$ with
complex coefficients,
$$
 \|[H_C,J]\|_2\ \ge\ \gamma\|J\|_2,                                        \tag{5}
$$
where $H_C$ is the Hamiltonian of the component. Indeed distinct edges
give orthogonal Pauli strings. The contribution on $ij$ to the squared
norm, divided by $w_{ij}^2$, is
$$
 |b x_i+x_j|^2+|x_i+b x_j|^2+
 2|y_i+y_j|^2+|b z_i-z_j|^2+|z_i-b z_j|^2 .
$$
This follows by the Pauli commutators; the first and last two-term
forms have least eigenvalue $(1-|b|)^2$. Summing proves (5).

Now $B$ commutes with $Z_{\rm tot}$, so $\widetilde B$ does too
because $\widetilde{Z_{\rm tot}}=-Z_{\rm tot}$. By (3), $R(A)$
commutes with $\sum_i P_i^{-1}Z_iP_i$. Take normalized partial trace
outside $C$. Commutators with terms supported on the discarded sites
trace to zero. Thus the reduced $R(A)$ commutes with the restriction $J$
of this one-body sum to $C$, which is nonzero by orthogonality and
invertibility.

Normalized partial trace is operator-norm contractive (average diagonal
compressions). The reduction of $e^{-2tH}$ equals $D_C=r e^{-2tH_C}$
where $r$ is the normalized trace of the exponential on the other
components. It is at least $e^{-2tM}$ in the sense $D_C\succeq e^{-2tM}I$.
In the eigenbasis of $H_C$, the scalar mean-value theorem gives
$$
 \|[D_C,J]\|_2\ge 2t e^{-2tM}\|[H_C,J]\|_2 .
$$
Indeed the magnitude of the derivative of $r e^{-2ts}$ is at least
$2t e^{-2tM}$ throughout the interval of eigenvalues. But by (4) and
commutation the left side is at most
$2(2e^{tM}+\epsilon)\epsilon\|J\|_2$. This proves (1), without requiring
the gauge to be unitary or well-conditioned.

### 3. A four-terminal test

Use [Cai and Liu, Definition 13 and Theorem 15](https://doi.org/10.4230/LIPIcs.ICALP.2020.23).
A signature sums weights of perfect matchings with the indicated
dangling bits prescribed. Each vertex must have exactly one incident
chosen edge. Thus a signature has fixed parity. Joining two terminals
by an edge sums their common bit. Bit complementation can be inserted
by a degree-two vertex, so matrix products, traces, transposes and
bit complements preserve realizability. Extra subdivisions with an
even number of such vertices avoid self-loops or repeated edges if
needed. A positive scalar is available by a separate forced edge.

For an even four-terminal signature, order each matrix axis by its
parity (00,11; 01,10). The two blocks have the form
$$
 \begin{pmatrix}d_1&a_1\\a_2&d_2\end{pmatrix},\qquad
 \begin{pmatrix}b_1&c_1\\c_2&b_2\end{pmatrix}.
$$
The quoted theorem says that, for nonnegative entries, realizability
is equivalent to each of the four products $d_1d_2,a_1a_2,b_1b_2,c_1c_2$
being at most the sum of the other three. The necessary direction can
also be seen by superposing two matchings with complementary boundary
strings and interchanging colors along the path from the first
terminal. The other endpoint identifies one of the three other
complementary pairs. The operation preserves product weight and is
reversible, giving the inequality.

For an arbitrary matching signature $B$, the matrix $\widetilde B$
is a complemented transpose up to one overall sign: the sign on a
row-column pair $x,y$ is $(-1)^{|x|+|y|}$, constant on the support.
Thus $R(B)$ up to sign is an even matching signature, as is its
normalized partial trace down to any two sites.

Write $D$ for the normalized partial trace of $R(A)$ down to a
specified pair. By (3) and cyclicity on the discarded sites, $D$ is
similar up to nonzero scalar to such an even signature, itself fixed
by tilde. In the blocks above this last condition says $d_1=d_2=d$,
$b_1=b_2=h$. The eigenvalues before common rescaling are
$d\pm\sqrt{a_1 a_2}$ and $h\pm\sqrt{c_1 c_2}$.
Since $|d^2-h^2|\le a_1a_2+c_1c_2$, the four eigenvalues of $D$,
counted with multiplicity, admit a pairing such that
$$
 \left|(\lambda_1+\lambda_2)^2-(\lambda_3+\lambda_4)^2\right|
 \ \le\ |\lambda_1-\lambda_2|^2+|\lambda_3-\lambda_4|^2 .                    \tag{6}
$$
The absolute values allow even a complex overall rescaling.

### 4. Quantitative contradiction

Take the pair to be an edge of maximum weight $w$. Suppose the time
bound of (2) holds but $\epsilon\le tq/512$. Write $D_0$ for the
normalized two-site reduction of $I-2tH$. Since $q\le w\le M$,
$tM\le1/256$. Taylor's formula and (4) give
$$
 \|D-D_0\|\le (2e^{tM}+\epsilon)\epsilon+4t^2M^2
              \ \le\ 11tq/512\ <\ \eta:=tq/32 .
$$
Indeed $\|e^{-2tH}-I+2tH\|\le 2t^2M^2e^{2tM}$.
All other edges reduce to scalar terms, so the Hermitian $D_0$ has
eigenvalues
$$
 s,\quad s,\quad s-2tw(1+b),\quad s+2tw(1-b),
 \qquad s=1-tb(W-w).
$$
Their diameter is $4tw$. In **every** pairing the absolute difference
of the two pair sums is at least $4tq$: it is either $4tw$ or $4tq$.

Even if $D$ is nonnormal, its eigenvalues can be matched to this list
within $7\eta$. In fact, along the segment from $D_0$ to $D$ all
eigenvalues lie in the union of radius-$\eta$ disks about the list,
by the resolvent norm of a normal matrix. Each connected component
retains its eigenvalue count by continuity. Its centers are within
$6\eta$ of one another, proving the claim with multiplicity.

The absolute difference of the pair sums for $D$ is therefore
at least $4tq-28\eta>3tq$. Also
$|\operatorname{tr}D|\ge4(1-2tM-\eta)>2$.
Thus the left side of (6) exceeds $6tq$. But each difference on
the right has magnitude at most $4tw+2\eta<5tw$, so the right
side is at most $50t^2 w^2\le (50/256)tq$. This contradiction
proves (2).

\newpage

### 5. Sharp single-edge criterion

For comparison, take just two qubits. Consider either $G=e^{-sK}$
with $s>0$, or $G=I-sK$ with $0<s<1/(1+b)$. Denote its two
nontrivial eigenvalues by $0<u<1<v$:
$$
 (u,v)=(e^{-s(1+b)}, e^{s(1-b)})\quad\text{or}\quad
 (1-s(1+b),1+s(1-b)).
$$
Then $G$ belongs to the matching class, including arbitrary independent
complex gauges, **if and only if**
$$
                       uv\le1,\qquad u^2+v^2\ge2 .                           \tag{7}
$$

For necessity, transform to a nonnegative matching signature $B$,
making it even by a one-bit flip if necessary. Apply the four-product
test to $B$ itself. The eigenvalues of $B\widetilde B$ are
$$
 (\sqrt{d_1d_2}\pm\sqrt{a_1a_2})^2,\qquad
 (\sqrt{b_1b_2}\pm\sqrt{c_1c_2})^2 ,
$$
by multiplying the blocks. By (3) these are a common multiple of
$1,1,u^2,v^2$, and that multiple must be positive. Thus for some
pairing $(x,y),(z,r)$ of $1,1,u,v$ the four tested products are
proportional, in some order, to
$(x+y)^2,(x-y)^2,(z+r)^2,(z-r)^2$.
The test says $2xy\le z^2+r^2$ and $2zr\le x^2+y^2$.
Pairing $v$ with a one fails since $2v>1+u^2$. The remaining
choice gives (7).

Conversely the common cyclic Pauli rotation in the introduction
turns $K$ into $(bI-XX+YY+bZZ)/2$. The resulting $G$ is the identity
in the odd block, with even diagonal $(v+u)/2$ and off-diagonal
$(v-u)/2$. Its four products pass exactly under (7), so sufficiency
follows from Cai and Liu's theorem.

For example, the exponential never passes for $b<0$. For $0<b<1$
it passes exactly when $\log\cosh(2s)\ge2bs$, which holds at all
sufficiently large $s$ but fails for small positive $s$.
The ratio $\log\cosh(2s)/(2s)$ strictly increases from zero to one
by strict convexity of $\log\cosh$ on the positive axis.
Thus one really does need a short-time restriction in (2).
At the excluded parameter $b=0$ the two inequalities hold even at
arbitrarily small time. This is consistent with the known XY algorithm.

These are restrictions on two specific representations, not a resolution
of [Marwaha and Sud, Conjecture 2](https://arxiv.org/pdf/2604.13026v1).
In particular, nothing here requires a general energy estimator to
approximate the Gibbs operator in operator norm.
