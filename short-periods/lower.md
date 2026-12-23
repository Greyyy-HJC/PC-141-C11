# Transfer columns with three or four fundamental links

On a four-dimensional periodic hypercube of every integer side $L\ge3$, in the defining representation of $SU(3)$ with probability density proportional to $\exp(2\sum_p\operatorname{Re}\operatorname{Tr}U_p)$ relative to product Haar probability, we obtain

$$
u=E[\operatorname{Re}\operatorname{Tr}U_p/3]>0.4541 .
$$

Each unoriented square is counted once. The lower endpoint $0.4541$ holds in every periodic subsequential limit by bounded continuity. The [previous supplement](https://github.com/Greyyy-HJC/PC-141-C11/tree/1c241e41d51b4268f385878bf0ee803920f0bf0c/followup) to [#4871](https://github.com/OpenRSI-Foundation/physics-commons/issues/4871) gave $0.4519$ for $L\ge16$. We first extend that result to $L\ge3$ independently of the new transfer columns. The stronger estimate uses the colour representation at each corner to control four occupied links. All displayed decimal parameters are exact rationals. [lower.py](lower.py) checks the finite calculations.

## 1. Short periods and the conditional estimate

We use the transfer and divergence identities in [the original proof, sections 1–4](v2/baseline/lower.md), and the ordered label notation in [the previous supplement](v2/lower_next.md). Their analytic inputs apply to $L\ge3$ for the following reasons.

* A positive link is given by its tail and positive direction. Even on a side-three circle the two steps from a site in opposite directions use distinct links. Each elementary square uses four distinct links. The six squares through a link are distinct and, in pairs, meet in just that link. The same statement for the four spatial squares through a spatial link gives the disjoint neighbouring endpoint factors in the common-link projection argument.
* There are twenty exterior faces incident to a fixed spatial square $p$. Its translate $p'$ one time step away has disjoint links. Exactly four temporal squares contain one link of each. For $L=3$ the step backward from time zero reaches time two, so it adds no second face between times zero and one. These are precisely the incidences in the two divergence estimates.
* The transfer trace has one factor per slice for either parity. The positive kernel has nonnegative character coefficients, and the remaining $L-1$ factors in the cut are a positive power of the same positive operator. There is no use of two disjoint thick time slabs. The one-link and one-square Peter–Weyl spaces depend only on the distinct link variables. The Haar derivatives and all local character identities are unchanged.

Here we need only a short conditional estimate. For a square with $k$ free sides in any pinned configuration put

$$
(M_0,M_1,M_2,M_3,M_4)=(1,0.9017,0.8417,0.8000,0.7688).
$$

These bound the norm of the mean product by [the original score argument](v2/baseline/upper.md), sections 1–2. Each free side receives weight $1/k$ transported along the original prefix. Every other affected square meets one such side and there are $5k$ such squares. This is the only incidence used to obtain the initial cost $5/k$. The affine bound for a cost $C$ is $B(C)=\min_i\{m_i+2(C-c_i)/b_i\}$, by the polynomial test in [the previous upper proof](v2/upper_next.md), section 1.

Pin $p$ and let $f$ be a neighbouring square. Condition additionally on $f$ when bounding its external second derivatives. The inserted matrices are now fixed and the cost for $f$ is at most

$$
C_f=\frac19\sum_{e\in f\setminus p}
\sum_{\substack{h\ni e\\h\ne f}} M_{|h\setminus(p\cup f)|} .
$$

In this formula a square denotes its unoriented links. The four coplanar neighbours have $C_f=40139/30000$ at $L=3$ and $C_f=4/3$ for $L\ge4$. The sixteen other neighbours have $C_f=6713/5000$ for all $L\ge3$. The verifier generates each square through a link by a signed perpendicular shift on the torus and tests the stated incidence conditions for $L=3,4,5,6$. Starting at the origin, all vertices in this enumeration lift to $[-2,3]^4$. Reduction preserves their equalities for every $L\ge6$, and all signed shifts are generated directly. Thus the last size covers all larger sides. In particular

$$
m=B(6713/5000)<0.777,\qquad n=M_1=0.9017.
$$

Use $0.777$ for the neighbour and $n$ for the temporal connector in the original divergence bound. With $x+iy=\operatorname{Tr}U_p/3$ and $C=E[x_px_{p'}]$, that gives

$$
C\le E\mathcal P(x,y),\quad
\mathcal P=x^2-(2\ell-\kappa\ell^2)G+\ell^2(\Delta G/2+2\Psi),
\quad \kappa=8/3+(5/2)\,0.777+0.9017/2 .
$$

Here $G,\Delta G,\Psi$ are the three trace polynomials in equation (2) of the original lower proof. The checker replays their interpolation test. With the earlier transfer weights unchanged, $\ell=0.175$, slope $7.1138$ and margin $0.00001$, the character test of section 5 below already gives $u>0.4519$ for $L\ge3$.

## 2. The new input spaces and the scalar inequality

Use the original Hilbert–Schmidt vectors $J_0,J_1$ with $J_0^*J_0=\rho$, $\operatorname{Re}\langle J_0,J_1\rangle=u$ and $\|J_1\|^2=C$. All local projections concern the four links around $p$, oriented along its cycle. Write $+$ and $-$ for $3$ and $\bar3$. The ordered label tuple $z$ has $f$ fundamental entries, $h$ higher entries, $N=f+h$ nontrivial entries and $j$ consecutive triples with a common arrow. Thus $j$ is 0, 1 or 4. Let $s=E_\rho N/4$ and $h_*=E_\rho h/4$.

Let $P_k$ select $k$ fundamental and $4-k$ trivial labels for $k=0,1,2,3$. Define $P_4$ differently. Take the two uniform tuples $++++$ and $----$ together and remove the rank-one projection $\Pi$ onto $\Omega=(\chi_3+\chi_{\bar3})/\sqrt2$ of the plaquette product. Retain $\Pi$ in the residual input space. The three-link singlet projection $Q$ of the previous proof is supported on $j=1$. Its common-link inequality is

$$
E_\rho\Pi\le (s-h_*)/4+ E_\rho(j-4\Pi-9Q)/32. \tag{1}
$$

Write $K_p$ for the product of the four normalized local convolutions and $O$ for multiplication by $x$. As before set $A_k=K_p^{-1/2} O K_p^{1/2}P_k$. This uses the inverse only on finitely many local labels, and $J_1P_k=J_0 A_k$. Use the following weights on $P_0,\ldots,P_4$ and on their orthogonal complement:

$$
(a,b,e,l,u_4,c)=(0.33972,0.51086,0.66735,0.76720,0.628,0.83551).
$$

Let $W$ be the corresponding weight operator and $\xi_k$ the reciprocal of the weight on $P_k$ minus $1/c$. Put $t=0.17221$, $r=0.49255$, $M=1.743$ and $\theta=\xi_0 M+c-a-4t>0$. Young's inequality for the right projections of $J_0,J_1$ gives

$$
2u\le E_\rho W+C/c+\xi_0 M E_\rho\Pi
+\sum_{k=1}^4\xi_k E_\rho(A_k A_k^*)
$$

using $A_0A_0^*\le M\Pi$. Subtract $a+tN+rh$ from $W$. On $\Pi$ the difference is $c-a-4t$, so its contribution combines with the vacuum term to give $\theta E_\rho\Pi$. Insert (1). It will suffice to show, on the complement of $\Pi$,

$$
\sum_{k=1}^4 \xi_k A_k A_k^*
\le a+tN+rh-W-\theta j/32+9\theta Q/32 . \tag{2}
$$

The four ranges avoid $\Pi$, as will also follow below. Equation (2) then implies

$$
2u\le a+\alpha s+\beta h_*+C/c,\qquad
\alpha=4t+\theta/4,\qquad \beta=4r-\theta/4 . \tag{3}
$$

## 3. Columns with a trivial input link

Split $O$ into its two trace signs divided by six. A route to an output tuple consists of its input tuple and the common trace sign. For sign $+$ the one-edge tensor rules are $0\to +$, $+\to6$ or $-$, and $-\to0$ or $8$. Conjugate all labels for the other sign. Let $m_k(z)$ count the routes from $P_k$. For $k=1,2,3$ no route reaches a uniform fundamental output: the trivial input forces the trace arrow while an occupied input cannot give that arrow.

Write $\lambda_R$ for the normalized convolution eigenvalue and $\lambda=\lambda_3=\lambda_{\bar3}$. The original kernel expansion checks $0.42253\le\lambda\le0.42254$, $\lambda_6=\lambda_{\bar6}\ge0.1359$ and $\lambda_8\ge0.1622$. Use $d_R$ for these lower floors with $d_0=1$ and $\bar d=0.42254$. On each input tuple the squared norm of multiplication by either trace divided by six is $1/36$ times the input squared norm, by integration over a trivial link. As in the previous two-input calculation, at fixed output use Cauchy–Schwarz on the $m_k(z)$ incoming vectors. Summing the squared projections of each trace vector over outputs gives, for $k=2,3$,

$$
A_k A_k^*\le D_k,\qquad
D_k(z)=\frac{m_k(z)\bar d^k}{18\prod_i d_{z_i}},
$$

with zero on unreachable tuples. Indeed dividing by $D_k(z)$ leaves a coefficient at most 18 per squared trace vector, and $18\cdot 2/36=1$.

On $\Pi^\perp$ define the remaining diagonal allowance

$$
R(z)=a+tN+rh-W(z)-\theta j/32-\xi_2D_2(z)-\xi_3D_3(z).
$$

The verifier tests $R(z)\ge0$ for all $7^4$ ordered tuples using $0,+,-,6,\bar6,8$ and one symbol for any other higher label. On the uniform fundamental output $W(z)=u_4$ on the indicated complement.

**Exact fractions in column one.** Each reachable tuple has exactly one route, and lies in the range of $Q$ after the two internal indices of the three new arrows have been contracted. For an input arrow $S$ and a fixed sign, the defect representation $T$ carries the fraction $\dim T/9$ of that sign's squared norm. To see this, integrate the other three links to one Haar variable. The quadratic form after projecting the defect to $T$ commutes with independent left and right rotations of the input link, since the Haar variable can be rotated inversely. It is scalar on the input matrix coefficients by irreducibility. Average over the nine orthonormal inputs $\sqrt3\,S_{ij}$. Haar orthogonality for the other path cancels the factor three and sums the nine coefficients of the trace representation on the defect. The sum of the squared norms of all matrix coefficients of the tensor product projected to $T$ is $\dim T$, by a unitary change to irreducible summands. This proves the fraction, with the separate factor $1/36$ from the trace normalization.

Let $R_1(z)=R(z)+9\theta/32$ on the reachable singlet subspaces. For each possible position and input arrow the verifier proves

$$
\sum_{\text{sign},T}
\frac{\xi_1\dim T}{324\,d_3^2\,d_T R_1(z)}<1 .
$$

The ratio of the convolution eigenvalues is $1/(\lambda^2\lambda_T)$. Thus this bounds the squared norm after weighting each output by $\sqrt{\xi_1/R_1(z)}$ and proves (2) for column one on these subspaces.

## 4. Four aligned arrows and the corner calculation

The possible outputs from $++++$ for one trace sign have entries in $\{-,6\}$ and for the other in $\{0,8\}$. Conjugate these sets for $----$. None is reachable from columns one to three. Indeed a trivial input in those columns requires a fundamental output of the trace sign, whereas every occupied input link in the same route must give a different label. In $\{-,6\}$ a trace producing a trivial-input $-$ cannot produce $6$. The same reasoning applies to the conjugate set. The verifier checks the disjointness directly.

The two uniform inputs have one three-dimensional index and its dual at each vertex. The local gauge action there splits this pair into the scalar and traceless matrix spaces, of types $1$ and $8$. Thus each uniform input splits into sixteen orthogonal patterns $\tau\in\{1,8\}^4$. Multiplication by a trace and projection to output link labels commute with the four vertex gauge actions, so distinct patterns have orthogonal outputs. On the all-scalar pattern the two inputs are the two loop characters. Removing $\Pi$ leaves their difference. Multiplying it by $O$ cancels the mixed character product, leaving $(\chi_3^2-\chi_{\bar3}^2)/6$ up to input normalization. This has only sextet and fundamental loop characters, with the latter in the difference direction. Hence there is no vacuum or $\Pi$ output. Every other pattern has a nonscalar corner and also avoids both.

**Corner factors.** For a fixed trace sign write $B$ for its fundamental space. On a link the input representation $S$ tensored with $B$ contains each allowed output $T$ once. Choose isometric intertwining inclusions $i_T:T\to S\otimes B$. At a vertex between outputs $T,U$ the trace contracts the two $B$ indices. In matrix coefficient coordinates the resulting map on a corner matrix $X$ is, up to transposition of index conventions,

$$
D(X)=i_T^*(X\otimes I_B)i_U.
$$

To check the normalization, the input link has coefficient basis $\sqrt3\,S_{ij}$ and the output basis $\sqrt{\dim T}\,T_{ij}$. The squared factor $3/\dim T$ for this link can be distributed equally to its endpoints. The raw squared scalar-channel norm is $\mathbf1_{T=U}\dim T/3$, obtained at $I/\sqrt3$. The sum of squared norms over all nine matrix units is $(\dim T)(\dim U)/3$. Indeed for $P_U=i_U i_U^*$, summing $(E_{ab}\otimes I)P_U(E_{ba}\otimes I)$ gives $I\otimes\operatorname{Tr}_S P_U$, and the partial trace is $(\dim U)I_B/3$ by irreducibility. Take the trace against $i_Ti_T^*$. The eight traceless directions have a common squared norm by equivariance. After the endpoint factors the squared norms for the two types are

$$
K_1(T,U)=\mathbf1_{T=U},\qquad
K_8(T,U)=\frac{\sqrt{(\dim T)(\dim U)}-\mathbf1_{T=U}}8 .
$$

For fixed output labels the four maps act on separate pairs of endpoint indices. The trace contraction has therefore factored into a tensor product, and its squared norm on pattern $\tau$ is $\prod_i K_{\tau_i}(z_{i-1},z_i)$, before the factor $1/36$.

For one input orientation, sum over the two signs and their ordered outputs, omitting the $\{0,8\}$ branch for the all-scalar pattern by the cancellation above. Use multiplicity $m(z)=2$ on the shared $\{0,8\}$ branch and 1 otherwise. This is Cauchy–Schwarz for the only possible overlap between the two input orientations. On the all-scalar pattern the remaining orientations have disjoint outputs and their fundamental difference has the same scalar allowance on both tuples. The verifier checks for each pattern

$$
\sum_z\frac{\xi_4\,m(z)\,\bar d^4}{36\,R(z)\prod_i d_{z_i}}
\prod_i K_{\tau_i}(z_{i-1},z_i)<0.8 .
$$

Only nonzero factors are used, and $R(z)>0$ there. Conjugation gives the identical estimate on the other input orientation. The product of corner factors is evaluated by taking the exact square root of its rational square, checking the result by squaring. This proves $\xi_4 A_4A_4^*\le R$ on its output support. Since this support is disjoint from that charged by column one, (2) follows.

## 5. Character certificate

Use $\ell=0.17434$, slope $b_*=8.038$, margin $\epsilon=0.00001$ and threshold $u_*=0.4541$. For a one-link label $T$ put $z_T=\alpha\mathbf1_{T\ne0}+\beta\mathbf1_{T\text{ higher}}$ and

$$
F_T=\mathcal P-(2+b_*)cx+c(a+b_*u_*+z_T)+\epsilon.
$$

Let $a_T$ be the coefficient of $\chi_T$ in $k=\exp(6x)$ and $\pi_T$ the one-link probabilities. By the original insertion identity, (3) gives

$$
0\le c(a+\alpha s+\beta h_*-2u)+E\mathcal P
=b_*c(u-u_*)-\epsilon+\sum_T(\pi_T/a_T)[F_T k]_T .
$$

Apply $\pi_T/a_T\le\dim T$ to the positive coefficients of the degree-32 Taylor truncation of $k$ multiplied by $F_T$. To bound the omitted terms multiply $6^{33}(34/28)/33!$ by the sum of absolute monomial coefficients of $\mathcal P-(2+b_*)cx$ plus the largest absolute value of $c(a+b_*u_*+z_T)+\epsilon$. This is the dimension-weighted character norm bound of [the previous proof](v2/lower_next.md#3-closing-the-character-estimate). The sum of the two charges is below $\epsilon$, giving $u>u_*$. The same check with threshold raised by $0.0001$ fails. The separate first calculation uses the previous transfer constants in (3) and the parameters at the end of section 1.

Run `python3 -I lower.py` in this directory. Both lower thresholds, the small-torus geometry, the sector inequalities and the finite character sums are checked offline. [A separate calculation](corners.py) evaluates all 648 entries of the eight Gram matrices in section 4 on matrix units. The analytic identities and representation-theoretic arguments require mathematical review.
