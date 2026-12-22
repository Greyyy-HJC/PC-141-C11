# A two-fundamental transfer column for the lower endpoint

Use the measure and notation of [the original lower bound](baseline/lower.md), sections 1–4, from [Physics Commons #4871](https://github.com/OpenRSI-Foundation/physics-commons/issues/4871). For every integer side $L\ge16$ of the four-dimensional periodic hypercube, in the defining representation of $SU(3)$ with weight $\exp(2\sum_p\operatorname{Re}\operatorname{Tr} U_p)$, we obtain

$$
u=E[\operatorname{Re}\operatorname{Tr}U_p/3]>0.4519 .
$$

Thus every periodic subsequential limit has $u\ge0.4519$ by bounded continuity. There is no new assumption on the limit or the side parity. The [pinned comparison](https://github.com/Greyyy-HJC/PC-141-C11/tree/654809f37c8df14af1dd643b820f9987804a46cb) gave $0.4500$. Its transfer construction and divergence estimate also build on [#4309](https://github.com/OpenRSI-Foundation/physics-commons/issues/4309) and [#4325](https://github.com/OpenRSI-Foundation/physics-commons/issues/4325).

The improvement retains the column with two fundamental inputs and two trivial inputs. It counts the possible ways of producing each **ordered** output label tuple, and keeps track of exactly which tuples can support the three-link projections. All decimals are rational. [lower_next.py](lower_next.py) checks the finite calculations.

## 1. Local operators and the extra column

Use $x+iy=\operatorname{Tr}U_p/3$ and $C=E[x_p x_{p'}]$ for a translate one time step away. Recall the Hilbert–Schmidt vectors $J_0,J_1$ of the original section 3, with $J_0^*J_0=\rho$, $\operatorname{Re}\langle J_0,J_1\rangle=u$ and $\|J_1\|^2=C$. The transfer law $\rho$ is a positive state for both parities by the original section 1. Let $P_k$, for $k=0,1,2$, project onto exactly $k$ fundamental labels and $4-k$ trivial ones on the four links of the spatial square. All other links are spectators. We orient the local labels along the square. Write $+$ for $3$, $-$ for $\bar3$, and $0$ for the trivial label.

Let $O$ multiply by $x_p$ and $K_p$ be the product of the four local convolutions normalized by the trivial eigenvalues. Put $A_k=K_p^{-1/2} O K_p^{1/2}P_k$. The range before applying the inverse is supported on finitely many local labels. As in the original argument $J_1P_k=J_0 A_k$, so

$$
\|J_1P_k\|^2=\operatorname{Tr}(\rho A_k A_k^*).
$$

Use $\lambda=\lambda_3=\lambda_{\bar3}\ge d=0.42253$, $\lambda_6=\lambda_{\bar6}\ge g=0.1359$ and $\lambda_8\ge g_8=0.1622$. These are the normalized single-link convolution eigenvalues. The verifier checks all three floors by truncating the kernel as in the original section 1.

**Counting input possibilities.** Split $O$ into the two traces divided by six. Call a choice of ordered input tuple and trace sign a route to an output tuple $z$ if the local tensor rules allow that output on every link. For trace sign $+$ the rules are

$$
0\to +,\qquad +\to 6\text{ or }-,\qquad -\to 0\text{ or }8 .
$$

Conjugate all labels for trace sign $-$. The same sign applies to all four links. Each permitted output is counted once per input tuple and sign, regardless of the matrix indices. These rules give an upper bound on the possible contributions because matrix multiplication can further restrict the ranges. Let $m_k(z)$ be the number of routes from $P_k$. The verifier enumerates the tuples and signs and finds $\max m_1=1$, $\max m_2=2$.

For any vector $v$ on a fixed input tuple in either column, multiplication by either trace divided by six has squared norm $\|v\|^2/36$. Indeed there is at least one trivial input link, on which the vector is constant, and integrating that link makes the square product Haar. The fundamental character has Haar squared norm one.

**Two fundamental inputs.** Let $f$ and $h$ count the fundamental and higher labels of $z$, respectively. Define the diagonal operator $D_2$ on that tuple by

$$
D_2(z)=
\begin{cases}
m_2(z)/(18\,d^{f-2}g^h),&m_2(z)>0,\\
0,&m_2(z)=0 .
\end{cases}
$$

Every reachable output has $f\ge2$ because of the two trivial inputs. We claim $A_2 A_2^*\le D_2$. For a general input decompose it into the orthogonal tuple components. At fixed output $z$, bound the squared norm of the sum of the projected route vectors by $m_2(z)$ times the sum of their squared norms. Before division by $D_2(z)$ the convolution contributes a squared factor

$$
\lambda^2/\prod_i\lambda_{z_i}\le 1/(d^{f-2}g^h).
$$

Hence after division the coefficient on each squared projected trace vector is at most 18. Sum over output tuples. For each input component and sign, the squared projected norms sum to the squared norm of the entire corresponding trace vector. This proves $\|D_2^{-1/2}A_2\|^2\le18\cdot2/36=1$ on the support of $D_2$, as required. No orthogonality between routes arriving at the same tuple has been assumed.

**One fundamental input.** Let $Q=Q_3+Q_F+Q_H$ be the three-link singlet projection of the original section 3. Every route from $P_1$ lands in $Q$, since the three trivial inputs acquire one common arrow and the trace contracts both internal vertex pairs. As $m_1\le1$ there are no overlaps of distinct routes at an output tuple. Write $D_1=Q_3+Q_F+2.12 Q_H$. The single nontrivial input is the defect. One trace sign produces a defect in $0$ or $8$ and the other in a fundamental or a sextet. Use the norm $1/36$ separately for each sign and the worst allowed inverse factor within each. This gives

$$
\|D_1^{-1/2} A_1\|^2\le
\frac{\max\{1,1/(2.12g_8)\}+\max\{1/d,1/(2.12g)\}}{36 d^2}<1.
$$

Consequently $A_1A_1^*\le D_1$. For the vacuum we retain $A_0 A_0^*\le M\Pi$ with $M=1.743$ and $\Pi$ the local projection onto $(\chi_3+\chi_{\bar3})/\sqrt2$.

## 2. Allocating the three columns by ordered tuple

Let $j(z)$ count the consecutive triples of identical fundamental arrows, with the four possible centres along the cycle. It is 4 on the two uniform arrow tuples, 1 on a three-arrow tuple with a distinct defect, and zero elsewhere. Let $N=f+h$ and write $H_{\rm count}=h$ for the local higher-label count. Set $s=E_\rho N/4$, $h_*=E_\rho H_{\rm count}/4$, where $E_\rho$ denotes the trace against $\rho$. These are single-edge probabilities by symmetry. Set $w=E_\rho\Pi$.

The common-edge argument of [the original section 4](baseline/lower.md#4-competition-at-a-common-edge) gives

$$
4w+E_\rho Q\le\tfrac89(s-h_*)+\tfrac19 E_\rho j .
$$

Indeed the overlap of two distinct three-link singlet projections centred at one spatial edge has norm at most $1/9$. On a block of fixed labels their sum over incident squares is bounded by $8/9$ times the fundamental indicator of the central edge plus $1/9$ times the number of allowed triples there. Summing over spatial edges counts the triples on each square exactly once, and there are equally many spatial edges and spatial squares. On a square the sum dominates $4\Pi+Q$. Retaining $j$ before any further estimate gives

$$
w\le(s-h_*)/4 + E_\rho(j-4\Pi-9Q)/32 . \tag{1}
$$

Use Young's inequality on the right columns of $J_0,J_1$ with weights

$$
a=0.3713,\quad b=0.545,\quad e=0.70,\quad c=0.792
$$

on $P_0,P_1,P_2,I-P_0-P_1-P_2$ respectively. Denote that diagonal weight operator by $W$. Put

$$
t=0.1745,\quad r=0.40,\quad
\xi=1/b-1/c,\quad\zeta=1/e-1/c,\quad
\theta=(1/a-1/c)M+c-a-4t>0.
$$

The three bounds of section 1 give

$$
2u\le E_\rho W+C/c+(1/a-1/c)Mw+\xi E_\rho D_1+\zeta E_\rho D_2 .
$$

Subtract $a+tN+rH_{\rm count}$ from $W$ inside the trace. On $\Pi$ the difference is $c-a-4t$ and combines with the vacuum cost to give $\theta w$. Both $D_1,D_2$ vanish there. Substitute (1). The residual operator vanishes on $\Pi$. On its orthogonal complement we need only verify

$$
W(z)-a-tN-rh+\theta(j(z)-9q)/32+\xi d_1+\zeta D_2(z)\le0 . \tag{2}
$$

Here $q=0$ unless $j=1$, when both eigenvalues $q=0,1$ of the possible singlet projection are tested. Set $d_1=q$ for $h=0$ and $d_1=2.12q$ otherwise. On $j=4$ the tuple-dependent data agree on both arrow blocks, so removing $\Pi$ poses no simultaneous diagonalization problem. All other terms in (2) are constant on each tuple.

The seven symbols $0,+,-,6,\bar6,8,\text{other}$ suffice. Any other irreducible label is higher, cannot arise from a route and has the same coefficients in (2). The verifier tests all $7^4=2401$ ordered tuples, with 2449 scalar cases including the split on $q$. Thus we obtain

$$
2u\le a+\alpha s+\beta h_*+C/c,\qquad
\alpha=4t+\theta/4,\quad \beta=4r-\theta/4. \tag{3}
$$

## 3. Closing the character estimate

Take the cubic bound $C\le E\mathcal P(x,y)$ of [the original section 2](baseline/lower.md#2-the-selected-face-in-the-divergence-estimate) with $\ell=0.177$ and $\kappa=8/3+(5/2)\cdot0.7531+0.9017/2$. This uses the [original conditional bounds](baseline/upper.md) for $L\ge16$. Set $u_*=0.4519$, $b_*=7.112$ and $\epsilon=0.00005$. For an output label $R$ set $z_R=\alpha\mathbf1_{R\ne0}+\beta\mathbf1_{R\text{ higher}}$ and

$$
F_R=\mathcal P-(2+b_*)c x+c(a+b_*u_*+z_R)+\epsilon.
$$

With $k=\exp(6x)$, $a_R=[k]_R$ its character coefficients and $\pi_R$ the one-edge probabilities, the original insertion formula and (3) give

$$
0\le c(a+\alpha s+\beta h_*-2u)+E\mathcal P
=b_*c(u-u_*)-\epsilon+\sum_R(\pi_R/a_R)[F_R k]_R.
$$

As in [the original section 6](baseline/lower.md#6-direct-character-certificate-for-the-cubic-polynomial), use $0\le\pi_R/a_R\le\dim R$. For the degree-32 Taylor truncation of $k$ the verifier sums the positive part of each output coefficient times its dimension. To cover the omitted terms it multiplies $6^{33}(34/28)/33!$ by the sum of absolute monomial coefficients of $\mathcal P-(2+b_*)cx$ plus the maximum absolute value of $c(a+b_*u_*+z_R)+\epsilon$. This works because the dimension-weighted absolute character norm is submultiplicative and $x,y$ each have norm one. The combined bound is strictly below $\epsilon$. This proves $u>u_*$. Increasing $u_*$ to $0.4520$ with these parameters fails the same finite test.

Run `python3 -I lower_next.py` from this directory. The arithmetic uses only Python's standard library. The column estimates, integration and operator arguments are written proofs for review.
