# A three-link projection bound for the SU(3) plaquette

## Result and relation to earlier work

On the four-dimensional periodic hypercube of any integer side $L\ge5$, use normalized independent Haar measures on the positive links, inverse matrices in reverse orientation and density $Z^{-1}\exp(2S)$, with $S=\sum_p\operatorname{ReTr}U_p$. Count each unoriented plaquette once. In the defining representation put $x+iy=\operatorname{Tr}U_p/3$ and $u=E x$. We obtain

$$
\boxed{u>0.450\quad (L\ge16)},\qquad u>0.4493\quad (L\ge5).
$$

Every periodic subsequential limit therefore has $u\ge0.450$, by bounded continuity. Translation and signed coordinate symmetries are used at finite volume. There is no parity, clustering or uniqueness assumption. This is partial progress on [PC-141, YM-C11](https://openrsi.foundation/openrsi-physics/#yang-mills/YM-C11) at $b=2$, or $\beta_W=6$. The target width is $0.001$.

This proof builds on Denis Titov's [#4309](https://github.com/OpenRSI-Foundation/physics-commons/issues/4309) and [#4325](https://github.com/OpenRSI-Foundation/physics-commons/issues/4325), especially the [transported derivatives and transfer construction](https://github.com/DTitovAI/physics-commons-research/blob/41d8d4b0aebd4da886b693c599a63ddd8a18ab7f/pc-141-ym-c11/plaquette.md) and [the sector, divergence and column arguments in §§5–9](https://github.com/DTitovAI/physics-commons-research/blob/f859abe43d6ece0d8308c9e23e08af5c367db674/pc-141-ym-c11-sector/proof.md). The latter gives $u>0.4468$. We evaluate the selected face's Hessian in the gradient direction, and count the two local colour singlets that the one-fundamental column shares with the vacuum column. They compete for the same fundamental edge. We retain the resulting cubic polynomial through the character sum. The stronger endpoint also uses two conditional bounds proved in [upper.md](upper.md). All terminating decimals in inequalities are exact. [lower.py](lower.py) checks the arithmetic and trace polynomials with Python's standard library.

## 1. Transfer probabilities

Choose a time direction. On a spatial slice use the product Haar $L^2$ space. Let $W$ multiply by the spatial Wilson weights and $P_g$ average over site gauge transformations. Write $K$ for the tensor product of one-link convolutions with $k(U)=\exp(2\operatorname{ReTr}U)$. The kernel $k(UV^{-1})$ is unchanged by simultaneous gauge changes of its arguments, so $K$ commutes with $P_g$, as does $W$. Set

$$
T=W^{1/2}P_g K W^{1/2},\qquad H=W^{1/2}T^{L-1}W^{1/2}.
$$

In the trace of $T^L$ the site integrations supply exactly the temporal links and the spatial half-weights combine to one copy per slice. Since $H=P_gH=HP_g$, we have $Z=\operatorname{Tr}(HK)$. The same cut works with spatial gauge-invariant multipliers on either end, or a central insertion in one temporal plaquette by changing the corresponding convolution kernel.

For an irreducible label $R=(p,q)$ of $SU(3)$ write $m_{Rj}$ for its multiplicity in $(3\oplus\bar3)^{\otimes j}$. Since $6x=\chi_3+\chi_{\bar3}$ as a group function, the character coefficient of $k$ is

$$
a_R=\sum_{j\ge0}\frac{m_{Rj}}{j!}.
$$

This expansion converges absolutely with dimension weights by evaluation at the identity. The fundamental tensor rule adds $(1,0),(-1,1),(0,-1)$ to a highest weight and its dual rule adds the negatives, omitting negative coordinates. Starting at $(0,0)$ this reaches every label. In particular $a_R>0$. By matrix coefficient orthogonality the eigenvalue of central convolution is its character coefficient divided by $\dim R$. Thus $K,T$ are positive trace class and $H$ is positive for both parities. Define

$$
\rho=K^{1/2}H K^{1/2}/Z,\qquad
\lambda_R=\frac{a_R}{(\dim R)a_0}.
$$

The mutually commuting one-link Peter–Weyl projections have a joint probability law under $\rho$. Denote the single-edge probabilities by $\pi_R$. For a central polynomial $F$ of the trace and its conjugate, denote its coefficient on $\chi_R$ by $[F]_R$, with the same notation for absolutely convergent character series. Temporal insertion and space-time symmetry give

$$
E F(U_p)=\sum_R\frac{\pi_R}{a_R}[F k]_R,\qquad
\frac{\pi_R}{a_R}\le\frac{\dim R}{a_0}\le\dim R. \tag{1}
$$

Indeed the inserted convolution has eigenvalue $[F k]_R/\dim R$. For the bound, insertion of $\chi_R/k$ gives $\pi_R/a_R$ up to duality of orientation. Its absolute expectation is at most $(\dim R) E(1/k)=(\dim R)\pi_0/a_0$. The trivial coefficient satisfies $a_0\ge1$. Reversal conjugates representation labels.

Call $3,\bar3$ fundamental and $p+q\ge2$ higher. Write $s$ for the probability of a nontrivial label and $h$ for that of a higher label. As in #4325 we use

$$
\lambda=\lambda_3=\lambda_{\bar3}\ge d=0.42253,\qquad
\min(\lambda_6,\lambda_{\bar6},\lambda_8)\ge0.1359.
$$

To check this truncate $k$ at Taylor power 32 in $6x$ to get $k_{32}$. The omitted sum with dimension weights is at most $T_*=6^{33}(34/28)/33!$ by the ratio bound, since $\sum_R(\dim R)m_{Rj}=6^j$. The checker uses $\dim(p,q)=(p+1)(q+1)(p+q+2)/2$, $[k_{32}]_R$ in the numerator and $[k_{32}]_0+T_*$ in place of $a_0$ in the denominator.

## 2. The selected face in the divergence estimate

For a spatial face $p$ put $f=x_p$. Use primes for its translate one time step away and set $C=E[ff']$. Use an orthonormal basis $H_i$ of traceless anti-Hermitian matrices for $-\operatorname{Tr}(AB)$. Then $\sum H_i^2=-(8/3)I$ by invariance and trace. Orient the four independent links around $p$ and let $A_j$ be their prefix before link $j$. For $H$ in the Lie algebra vary each link by

$$
U_j(t)=A_j^{-1}\exp(tH/4)A_j U_j.
$$

The transformation is triangular and Haar preserving. Each prefix of length $m$ changes by left multiplication by $\exp(mtH/4)$, so the transported generators stay constant along the flow. On the face product $P$ the action is $P\mapsto\exp(tH)P$. Denote its derivatives for $H_i$ by $D_i$, put $g_i=D_i f$, $G=\sum g_i^2$, and use $\Delta=\sum D_i^2$ on functions of $P$.

At a diagonal $P$ write $c_j=\cos\phi_j$, $s_j=\sin\phi_j$ for the three eigenangles. The gradient generator $H_g=\sum g_i H_i$ is diagonal with entries $-i(s_j-y)/3$. Write $\Psi=-\operatorname{ReTr}(H_g^2P)$. Directly,

$$
\begin{aligned}
G&=\tfrac19\sum_j(s_j-y)^2=\tfrac16+x/3-x^2/2+y^2/6,\\
\|\nabla y\|^2&=\tfrac16-x/3+x^2/6-y^2/2,\\
\Delta G&=(-1-12x+29x^2-11y^2)/9,\\
12\Psi&=-1+x+9x^2-9x^3+(7x+1)y^2.
\end{aligned} \tag{2}
$$

The Laplacian uses $\Delta x=-8x/3$, $\Delta y=-8y/3$ and the product rule. The last identity follows from $\Psi=\sum c_j(s_j-y)^2/9$. The checker verifies the trigonometric identities exactly on seven distinct rational points of the unit circle for each of the first two eigenvalues, with the third set by determinant one. The Laurent degrees in each variable are between $-3$ and $3$, so interpolation proves the identities.

Define $B=\Delta f+2\sum_i g_iD_iS$. Haar integration by parts gives $E[B\psi]=-E\sum g_i D_i\psi$ for smooth lattice functions. In particular

$$
E B^2=\tfrac83 E G+\tfrac12 E\Delta G-2E\sum_{ij}g_i g_j D_jD_iS .
$$

To see this, differentiate $B$ in the preceding identity. The term involving $D_j g_i$ uses $\sum_j g_j D_j g_i=D_iG/2$, since on $P$ the commutator contracts an antisymmetric structure tensor with two copies of the gradient. Integrate $-E\sum_i(D_i G)D_iS$ by parts once more.

The contracted second derivative has the fixed generator $H_g$ at the point of evaluation. The negative contribution of $p$ to this Hessian is exactly $\Psi$. Let $m$ bound the operator norm of the conditional mean of an attached plaquette, based at an endpoint of the shared link, given the four links of $p$. Let $n$ bound the operator norm of the conditional mean of one link given every other link. By unitarity we may always take $m=n=1$. For $L\ge16$ the conditional estimates of [upper.md](upper.md) permit $m=0.7531$, $n=0.9017$. The same bounds hold in reverse orientation by taking adjoints.

Each of the twenty other attached plaquettes has one varied link. The inserted matrix in the negative second derivative is a conjugate of $-H_g^2/16$, fixed given $p$, of trace norm $G/16$. Indeed we can orient the attached face to use the varied link first and in the same direction. Conditional averaging therefore gives at most $mG/16$ per face. Hence

$$
E B^2\le (8/3+5m/2) E G+\tfrac12 E\Delta G+2 E\Psi.
$$

For $E[BB']$ integrate $B$ by parts against $B'$. The frames and coefficients on $p'$ depend on disjoint variables from those on $p$. Only four temporal faces contain one link of each square. Each mixed trace has two generator insertions with Hilbert–Schmidt norms $\sqrt G/4$ and $\sqrt{G'}/4$, and two temporal connectors occurring once each. Pin all links except one connector. Both generators and their frames are then fixed. Replacing that connector, or its inverse, by its conditional expectation bounds the averaged trace in absolute value by $n\sqrt{GG'}/16$ by Hilbert–Schmidt Cauchy–Schwarz. Including the action factor two gives $|E[BB']|\le n EG/2$. The local counts hold also on odd sides $L\ge5$.

Finally $E[(B-B')(f-f')]=-2EG$. Expand the nonnegative expectation of $(f-f'+\ell(B-B'))^2/2$. Put

$$
\kappa=\frac83+\frac52 m+\frac12 n,\qquad
\gamma=2\ell-\kappa\ell^2. \tag{3}
$$

Retaining the entire cubic polynomial from (2) gives

$$
C\le E\mathcal P(x,y),\qquad
\mathcal P=x^2-\gamma G+\tfrac12\ell^2\Delta G+2\ell^2\Psi. \tag{4}
$$

## 3. Three consecutive fundamental links

Let $O$ multiply by $f$ on the spatial slice, and use Hilbert–Schmidt vectors

$$
J_0=H^{1/2}K^{1/2}/\sqrt Z,\qquad
J_1=H^{1/2}O K^{1/2}/\sqrt Z.
$$

The transfer trace gives $J_0^*J_0=\rho$, $\operatorname{Re}\langle J_0,J_1\rangle=u$ and $\|J_1\|^2=C$. All projections below are on the four spatial links of $p$, extended by identity on spectators. Write $N$ for the number of nontrivial labels there, $p_j=\Pr(N=j)$ and $h_1$ for the probability that the only nontrivial label is higher. Split $p_4=r_F+r_H$ into all fundamental and at least one higher. Then

$$
\sum_j j p_j=4s,\qquad h_1+r_H\le 4h.
$$

Write $P_0$ for the local vacuum projection and $P_1$ for exactly one fundamental link with the other three trivial. The normalized function $\Omega=(\chi_3(P)+\chi_{\bar3}(P))/\sqrt2$ has local rank-one projection $\Pi$ and weight $w=\operatorname{Tr}(\rho\Pi)$. Let $K_p$ be the local convolution divided by $a_0^4$, with eigenvalues $\prod_e\lambda_{R_e}$. As $O1=\Omega/\sqrt{18}$, the vacuum gives

$$
\|J_1 P_0\|^2=\frac{w}{18\lambda^4}\le M w,\qquad M=1.743. \tag{5}
$$

In general the local operator $A=K_p^{-1/2} O K_p^{1/2}P_j$ for either of these two input projections gives $J_1 P_j=J_0 A$ with spectator identities understood. The inverse is used only on finite character subspaces. Thus an upper bound on $AA^*$ gives a bound on $\|J_1P_j\|^2$ by tracing against $\rho$.

Orient the four labels along the loop. The two fundamental labels are the two choices of arrow. On each arrow the Peter–Weyl matrix coefficients give the tensor product of a three-dimensional space at one endpoint and its dual at the other, with orthonormal basis $\sqrt3\,U_{ab}$ or its conjugate. For each edge $e$ of $p$, define $G_{e,p}$ as follows.

* Require the three consecutive links centred on $e$ to carry the same arrow.
* At the two internal vertices of this path project the incident pair of endpoint indices onto the normalized contraction $3^{-1/2}\sum_{i=1}^3 |i\rangle|i^*\rangle$. Act by identity on the remaining indices.

Take the orthogonal sum over the two arrows. These projections commute with the individual label projections. Matrix multiplication contracts consecutive indices, so each $G_{e,p}$ fixes $\Omega$.

For each choice of $e$, call the opposite link the defect. Restrict $G_{e,p}$ to one of three disjoint cases for the defect label. It may be trivial, fundamental with the opposite arrow from the triple, or higher. Sum over $e$ in each case to obtain projections $Q_3,Q_F,Q_H$ with probabilities $q_3,q_F,q_H$. The sums are orthogonal because a missing link, unique reversed arrow or unique higher link identifies the defect. In particular

$$
q_3\le p_3,\qquad q_F\le r_F-w,\qquad q_H\le r_H. \tag{6}
$$

For $Q_F$ the two all-equal arrow blocks supporting $\Omega$ are excluded.

**One-fundamental input.** We claim

$$
\|J_1P_1\|^2\le (q_3+q_F)+\tfrac{23}{10}q_H. \tag{7}
$$

For a single input label $3$ on one link, call that link the defect. Multiplication by either trace in $O$ creates an equal-arrow triple on the other links with both internal indices contracted. Projection onto an irreducible component on the defect preserves these contractions. On the defect $3\otimes3=6\oplus\bar3$ and $3\otimes\bar3=1\oplus8$. Thus the only fundamental output on it has arrow opposite to the triple. The dual input gives the conjugate possibilities. This proves the indicated support. The output label blocks from different input links or arrows are disjoint, since the defect is identifiable, the triple determines which trace was used, and the output representation on the defect determines the input arrow.

For a unit vector on a single input block the squared norm after multiplication by $O$ is exactly $1/18$. Integrating over the other three links makes the plaquette product Haar, and the two characters are orthonormal. Put $R=(Q_3+Q_F)+\tfrac{23}{10}Q_H$. For $A$ from $P_1$ the input convolution contributes $\lambda$ to the squared norm and the inverse output convolution contributes $1/(\lambda^3\lambda_T)$ for defect label $T$. On each block, hence on their orthogonal sum,

$$
\|R^{-1/2} A\|^2\le
\frac{1}{18 d^2\min\{d,(23/10)\,0.1359\}}<1
$$

using $\lambda_0=1$ and (1). Here the inverse of $R$ is on its support. Consequently $AA^*\le R$, proving (7).

## 4. Competition at a common edge

For a fixed spatial edge $e$ there are four incident spatial plaquettes, pairwise disjoint away from that edge. For two distinct such plaquettes,

$$
\|G_{e,p}G_{e,p'}\|\le1/9.
$$

Indeed work on fixed label blocks, where an incompatible arrow gives a zero projection. At one endpoint the two singlets pair the same three-dimensional index with two distinct neighbours. The overlap of their range inclusions is $1/3$ times the identification of the two free indices, by contracting the two normalized sums. At the other endpoint the contraction uses independent tensor factors and has the same norm. The two factors multiply. Reversing the physical link orientation merely exchanges a space and its dual.

On fixed label blocks let $j$ be the number of incident plaquettes with the required equal-arrow triple centred at $e$. When $j\ge1$, the sum of their $G_{e,p}$ has norm at most $1+(j-1)/9$. In fact, the map adding vectors from their ranges has a Gram matrix with identity diagonal and off-diagonal blocks of norm at most $1/9$. Bounding cross terms by products of vector norms gives the stated bound. For $j=0$ the sum is zero. Thus the operator bound in any block is $(8/9)\mathbf1_{e\text{ fundamental}}+j/9$.

Sum over spatial edges and divide by the number of spatial plaquettes, equal to the number of spatial edges in three dimensions. In any square with all four fundamental labels at most four triples can contribute. With just three fundamental labels at most one contributes, in a configuration counted by $p_3$ or $r_H$. Conversely the four projections on a square together dominate $4\Pi+Q_3+Q_F+Q_H$. On the all-equal arrow blocks each fixes $\Omega$ and their sum is positive on its orthogonal complement. The three other cases occupy disjoint blocks. By spatial symmetry and tracing with $\rho$, we obtain

$$
4w+q_3+q_F+q_H\le\frac89(s-h)+\frac{4r_F+p_3+r_H}{9}.
$$

Equivalently,

$$
w\le\frac{s-h}{4}+\frac{r_F-w}{8}
+\frac{p_3+r_H}{32}-\frac9{32}(q_3+q_F+q_H). \tag{8}
$$

This counts the *same* contraction at an edge in both the vacuum image and the three-link paths. Counting the vacuum image alone loses the last term in (8).

## 5. Rational elimination

Apply $2\operatorname{Re}\langle j,k\rangle\le z\|j\|^2+\|k\|^2/z$ to the right projections of $J_0,J_1$ onto $P_0,P_1,I-P_0-P_1$ with weights $a=0.332,b=0.523,c=0.714$. Put

$$
t=b-a=c-b,\qquad \xi=1/b-1/c,\qquad \theta=(1/a-1/c)M-2t>0.
$$

The $J_0$ contribution is $a+4ts+t h_1-t p_3-2t p_4$ by counting. The $J_1$ contribution is $C/c$ plus the extra weights on (5) and (7). Thus

$$
\begin{aligned}
2u\le{}& a+4ts+t h_1+C/c+\theta w-t p_3-2t(r_F-w)-2t r_H\\
&+\xi\big[(q_3+q_F)+\tfrac{23}{10}q_H\big].
\end{aligned}
$$

Substitute (8) and use (6). For the pairs $(p_3,q_3),(r_F-w,q_F),(r_H,q_H)$ each second variable lies between zero and the first. The respective coefficients per unit of the first variable at those two extremes are

| Class | Zero projected weight | Full projected weight |
|---|---:|---:|
| Three nontrivial | $-t+\theta/32$ | $-t-\theta/4+\xi$ |
| Four fundamental outside $\Pi$ | $-2t+\theta/8$ | $-2t-5\theta/32+\xi$ |
| Four nontrivial with a higher label | $-2t+\theta/32$ | $-2t-\theta/4+23\xi/10$ |

Both ends in the first two rows are nonpositive. The last row is bounded by $t$. Using $h_1+r_H\le4h$ leaves

$$
2u\le a+\alpha s+\beta h+C/c,\qquad
\alpha=4t+\theta/4,\qquad \beta=4t-\theta/4.
$$

## 6. Direct character certificate for the cubic polynomial

For the desired threshold $u_*$ use the following rational parameters.

| Sides | $m$ | $n$ | $\ell$ | $\kappa$ | $u_*$ |
|---|---:|---:|---:|---:|---:|
| $L\ge5$ | 1 | 1 | 0.16 | $17/3$ | 0.4493 |
| $L\ge16$ | 0.7531 | 0.9017 | 0.18 | $18751/3750$ | 0.450 |

Write $z_R=\alpha\mathbf1_{R\ne0}+\beta\mathbf1_{R\text{ higher}}$ and $\eta=0.00005$. For each label define the central polynomial

$$
F_R=\mathcal P(x,y)-10c x+c(a+8u_*+z_R)+\eta.
$$

The subscript selects the constant term according to the output label. Equation (1), applied separately to the common polynomial and the constant, and $\sum_R\pi_R z_R=\alpha s+\beta h$ give

$$
\begin{aligned}
0&\le c(a+\alpha s+\beta h-2u)+E\mathcal P\\
 &=8c(u-u_*)-\eta+\sum_R\frac{\pi_R}{a_R}[F_R k]_R .
\end{aligned}
$$

The first line follows from §§2 and 5. It suffices to bound the last sum strictly below $\eta$. For both rows [lower.py](lower.py) checks by exact rational arithmetic that

$$
\sum_R(\dim R)\max\{0,[F_R k_{32}]_R\}<2\cdot10^{-21}.
$$

This is a finite sum. The code starts at the trivial representation and uses the two fundamental tensor rules in §1. Multiplication by $x$ adds the two rules and divides by six. Multiplication by $y^2$ applies their difference twice and divides by $-36$. The largest retained level $p+q$ is at most 35. Equation (1) permits dropping all negative terms and charging the others at dimension weight.

For the tail write $\mathcal P-10cx=\sum_j b_j M_j$ in the six monomials $1,x,x^2,x^3,y^2,xy^2$. The dimension-weighted absolute character sum is submultiplicative, because tensor products have nonnegative multiplicities and preserve the product of dimensions. Both $x$ and $y$ have absolute sum one, so all six monomials have absolute sum at most one. Only the constant $c(a+8u_*+z_R)+\eta$ varies across output labels, and its contribution is bounded using its largest absolute value. Thus the omitted sum is bounded in absolute value by

$$
T_*\left(\sum_j |b_j|+\max_R |c(a+8u_*+z_R)+\eta|\right)<10^{-10}.
$$

Adding the two bounds proves $u>u_*$ in both rows. As a negative control, raising either threshold by $0.0001$ with all other parameters fixed makes this particular certificate fail. The finite calculations leave the operator and integration arguments for mathematical review.
