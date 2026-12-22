# Upper endpoint from transported generators at both ends of a link

On the periodic four-dimensional hypercube of any integer side $L\ge16$ let $U_e\in SU(3)$ be the defining link matrices, with $U_{-e}=U_e^{-1}$. Relative to product Haar probability on positive links take the density proportional to $e^{2S}$, where $S=\sum_f\operatorname{Re}\operatorname{Tr}U_f$ counts each unoriented elementary square once. For any square $p$ the result is

$$
u=E[\operatorname{Re}\operatorname{Tr}U_p/3]<0.6770.
$$

The closed upper bound holds for every periodic subsequential limit by bounded continuity. Given all four links of $p$, a square $q$ sharing one edge with $p$ has conditional mean matrix of operator norm at most **0.74799** in the same plane and **0.74886** otherwise. These estimates hold for every pinned tuple.

This extends the [upper proof of #4871](https://github.com/Greyyy-HJC/PC-141-C11/blob/654809f37c8df14af1dd643b820f9987804a46cb/upper.md), itself based on [#4325](https://github.com/OpenRSI-Foundation/physics-commons/issues/4325) and [#4309](https://github.com/OpenRSI-Foundation/physics-commons/issues/4309). The changes are a single-link estimate in the adjoint representation, a variation acting at both ends of each middle link, and an additional variation to estimate squares with several pins. All displayed decimal bounds and weights use exact rationals. [upper_next.py](upper_next.py) verifies the arithmetic and geometry using the frozen code from #4871.

## 1. Two conditional contractions

Use the real Hilbert–Schmidt inner product $-\operatorname{Tr}(HK)$ on traceless anti-Hermitian matrices. Let $Q$ be the oriented product of a square with some free sides. In a conditional Wilson law, consider smooth Haar-preserving variations with $Q(t)=e^{tH}Q$ for any unit $H$. Call $C$ a cost if it bounds the negative expected second derivative of the sum of all face terms except the chosen one, uniformly in $H$.

Write $m=\|E Q\|_{\rm op}$. Section 1 of the earlier upper proof gives a useful affine form. For each certified row $(c_i,m_i,b_i,T_i)$ of [the score table](baseline/upper.py),

$$
m\le B(C)=\min_i\{m_i+2(C-c_i)/b_i\}.
\tag{1}
$$

Indeed $b_i>0$, and taking expectations of the polynomial inequality (2) there and applying its score inequality (1) gives $b_i(m-m_i)\le2(C-c_i)$. This reasoning works on either side of $c_i$. The checker re-verifies all eight polynomial inequalities and derivative signs. We also use the earlier bounds

$$
(M_0,M_1,M_2,M_3,M_4)=(1,0.9017,0.8417,0.8000,0.7688)
$$

for a square with the indicated number of free links, with arbitrary other pins. The same $M_k$ applies to a consecutive free arc when its complement is fixed, by stripping the fixed unitary factors.

**Adjoint contraction.** Pin every link except one oriented link $V$. For any fixed unit traceless anti-Hermitian $K$ we claim

$$
\|E[V K V^{-1}]\|_{\rm HS}\le A=0.8021.
\tag{2}
$$

Let $\ell_j=2D_j S$ be the score under left translation of $V$ along an orthonormal Lie algebra basis $H_j$. For every unit $H$ the second derivative identity gives $E\ell_H^2=-2E D_H^2 S\le12M_1$. Indeed the link belongs to six squares, oriented to put $V$ first. On each term the insertion $-H^2$ has trace norm one and the conditional mean of $V$ has norm at most $M_1$. The covariance matrix of the eight scores is therefore bounded by $12 M_1 I$ in positive semidefinite order.

Put $Y=V K V^{-1}$ and $\mu=EY$. By integration by parts $E[(Y-\mu)\ell_j]=-[H_j,\mu]$. The map from a real square-integrable function to its vector of correlations with the scores has squared operator norm at most $12M_1$ by that covariance bound. Apply this to each real coordinate of $Y-\mu$ and add. Thus

$$
6\|\mu\|_{\rm HS}^2
=\sum_j\|[H_j,\mu]\|_{\rm HS}^2
\le12M_1(1-\|\mu\|_{\rm HS}^2).
$$

To see the factor six, diagonalize $\mu=i\,\operatorname{diag}(t_1,t_2,t_3)$ with $\sum t_j=0$. Each pair of indices gives two orthonormal off-diagonal generators with squared commutator norm $(t_i-t_j)^2$ each. The diagonal generators commute. Now $12M_1/(12M_1+6)<A^2$, giving (2). Inversion of the Haar variable gives the same conclusion for conjugation by $V^{-1}$.

## 2. A two-ended variation

There are two uses. To estimate a neighbour $q$, fix $p$ and let $q$ be the focus with $k=3$ moving sides. To estimate the marginal density at $p$, move the four focus sides of $p$ with $k=4$ as external parameters. In both cases write $r=1/k$. For a moving focus side $U$ with original prefix $F$ around the focus, define

$$
H_x=F^{-1}HF,\quad H_y=U^{-1}H_xU,\quad U(t)=e^{trH_x}U .
$$

All generators are computed from the original links. This moves the focus product by left multiplication with $e^{tH}$. The other five squares through this side each give a detour $V W Z$ with the same endpoints $x,y$ as $U$. In the focus plane there is one such detour (D). The other four run along the two transverse axes in either direction (T). For a D detour take $(a,b)=(c,d)$ and for a T detour take $(a,b)=(0,t_0)$. Here $t_0$ is a weight and $t$ is the variation parameter. Set

$$
\begin{aligned}
V(t)&=e^{taH_x}V,\qquad Z(t)=Z e^{taH_y},\\
W(t)&=e^{(tb/2)V^{-1}H_xV}\ W\ e^{(tb/2)ZH_yZ^{-1}} .
\end{aligned}
\tag{3}
$$

Thus $V(t)W(t)Z(t)=e^{t(a+b/2)H_x}VWZ e^{t(a+b/2)H_y}$. In the trace of this product times $U(t)^{-1}$ cyclicity leaves a single exponential with signed weight $2a+b-r$. The negative expected second derivative is bounded by $(r-2a-b)^2$ times the contraction for the detour square given the pins and the focus. Its frame is fixed under this conditioning.

The selected links for (3) are precisely the distinct moving links in the original enumeration. No additional edge of a detour is modified by another detour. The transformation is triangular in the order consisting of the focus first, then all moving $V,Z$, then the middle links. Conditional on earlier original variables, every factor undergoes a fixed left or right translation or both. This proves Haar preservation, including for the exterior variables alone when the focus is a parameter. We differentiate at zero with the original frames held fixed.

## 3. Outside squares and independence

Remove the focus and its direct-detour squares from all touched squares. Each remaining square $f$ avoids all focus links. For each second derivative on $f$, record two insertions in the cyclic trace, counting ordered pairs and including a repeated insertion for the diagonal second derivative. An insertion on a moving terminal link of a D detour (family C) has weight $c$ and sits at the focus vertex. A middle link has one insertion at each end, with weights $d/2$ or $t_0/2$. Each middle insertion is a unit generator transported from the focus through just its own connector, $V$ or $Z$. Reversing an edge changes a sign and exchanges left with right, leaving the physical insertion vertex unchanged.

The checks below verify that neither connector of a pair occurs on its outside square. All insertions on a given outside square belong to one weight family. Condition first on the focus and the previous pins, denoting this set of edges by $D_0$. There are at least three free sides of $f$. Use the following estimates in units of the product of the two weights.

* **Coincident vertices.** Fix the extra connector links of the two frames. The product of the two constant generators has trace norm at most one by Hilbert–Schmidt Cauchy–Schwarz. The remaining based product is a full square. Use (1) with the auxiliary cost of section 4 for $f$ and these pins.
* **Adjacent vertices.** For one of the insertion vertices $z$, keep its connector and the two edges of $f$ not incident to $z$ free, if all three are available. Fix all other links. The two edges form a consecutive subarc of the length-three segment between insertions. Neither edge shares a plaquette with the chosen connector, as checked by enumeration. Hence conditional on the fixed links the law factors between the connector and the pair of edges. Indeed every summand of $S$ depends on at most one of these two groups. The connector contracts the corresponding mean generator by (2), and the mean of the two-link product contracts by $M_2$. The resulting trace bound is $A M_2$.
* **Opposite vertices.** If both connectors are available, keep them free and fix all other links. They share no plaquette, so they are conditionally independent. Apply (2) to each generator and bound the trace by $A^2$.
* **Fallback.** When the necessary links are pinned, fix the frames and all sides of $f$ except a free arc. With all four sides free there are two consecutive links between insertions on at least one arc. With three sides free use one free link. The costs are $M_2$ and $M_1$ respectively.

In the noncoincident cases the two connectors are distinct. Family C gives only coincident pairs. For every arc argument the remaining trace contains two generator factors and otherwise unitaries, so its trace norm is bounded by the product of the Hilbert–Schmidt norms. The conditional factorizations above concern only groups separated by the displayed pinning.

## 4. One more variation for a pinned square

Here is the auxiliary cost used in (1) on a square $f$ with fixed links $D_1$. It supplies the coincident-vertex estimates above and the direct-detour estimates when the focus is $q$. Write $k=|f\setminus D_1|$. Give each free side of $f$ weight $1/k$ along the focus prefix as in section 2. For this auxiliary step use one-sided detour variations as in section 3 of #4871. Every moved link receives a left translation transported along the focus prefix and the preceding detour edges. Use weights $(c',d',c')$ on the three links of a D detour and $(0,t',0)$ on a T detour.

| $k$ | $c'$ | $d'$ | $t'$ |
|---|---:|---:|---:|
| 2 | 0.054 | 0.064 | 0.064 |
| 3 | 0.038 | 0.045 | 0.044 |
| 4 | 0.027 | 0.033 | 0.029 |

If any link selected for a nonzero detour movement is pinned, set all three weights of that detour to zero. The moving focus edge retains its weight. This operation preserves triangularity. For any square $h$ in this computation put $j=|h\setminus(D_1\cup f)|$. Compute $C(f,D_1)$ by adding the following terms.

* A direct-detour square contributes $M_j(1/k-\sum w)^2$, with the sum over its three actual detour weights. This follows by the common prefix identity after conditioning on $f$.
* On any other touched square the frame of every moved link avoids the square. Conditioning additionally on the frame leaves all its $j$ available edges free. Each diagonal term costs at most $M_j w_e^2$. For each ordered pair of distinct moved edges take $M_2 w_e w_g$ if $j=4$, and $M_1 w_e w_g$ otherwise, by fixing the complement of a free arc.

This finishes the recursion at the unconditional-in-the-pins constants $M_j$. The resulting bound on the based mean is $B(C(f,D_1))$, used separately at every occurrence. One can cycle the starting edge of $f$ to the prescribed base without changing this cost. Only the part of a frame along $f$ changes, and all of $f$ is already conditioned on for each neighbouring term. Reversing the orientation at a given base takes the adjoint and preserves the operator norm.

## 5. Finite checks and final comparison

The checker begins with the square $p$ at the origin in directions $(1,2,-1,-2)$ and visits all twenty choices of $q$. It builds a detour by translating the direct side by each signed perpendicular unit step, excluding the focus. Links are keyed by unordered endpoints. The six faces incident to any link are generated in the same way. This also tests whether two links can occur together in any Wilson term. For each outside square the program enumerates ordered insertion pairs, with a factor $1/2$ for each middle-link insertion. It checks the frame exclusions, pinning, noninteracting pairs and the following effective counts. A column $N_j$ denotes a coincident pair with $j$ free sides evaluated by section 4, not a single common value.

| Focus and family | $N_3$ | $N_4$ | $A M_2$ | $A^2$ | $M_1$ |
|---|---:|---:|---:|---:|---:|
| $p$, C | 0 | 48 | 0 | 0 | 0 |
| $p$, D | 0 | 10 | 10 | 0 | 0 |
| $p$, T | 0 | 48 | 64 | 16 | 0 |
| Any $q$, C | 2 | 32 | 0 | 0 | 0 |
| Any $q$, D | 0 | $15/2$ | $15/2$ | 0 | 0 |
| Coplanar $q$, T | 0 | 34 | 42 | 8 | 0 |
| Transverse $q$, T | $5/2$ | $63/2$ | $75/2$ | 6 | $13/2$ |

For $k=2,3,4$ the largest auxiliary costs encountered are respectively $2050812197/1250000000$, $2655992609/2250000000$ and $2208746057/2500000000$. Every step in the enumeration lies in $[-7,7]^4$, as checked in the baseline coordinate routine. For $L\ge16$ periodic reduction is injective on this box and introduces no extra unit separation within it. The signed coordinate and translation symmetries give every possible focus.

Write $v_C,v_D,v_T$ for the sums of the outside bounds including the half factors but omitting $c^2,d^2,t_0^2$, respectively. Let $w_D,w_T$ be the sums for the direct-detour squares before multiplying by their squared weight differences. The total is

$$
w_D(r-2c-d)^2+w_T(r-t_0)^2+v_C c^2+v_D d^2+v_T t_0^2.
\tag{4}
$$

A neighbour has three D and twelve T detours. For a coplanar neighbour all have three free sides after fixing $p$ and $q$. For a transverse neighbour two T detours have two free sides and the others have three. Using section 4 individually in these terms gives the following outward ceilings.

| Focus | $c$ | $d$ | $t_0$ | Upper bound on (4) | Mean bound from (1) |
|---|---:|---:|---:|---:|---:|
| Coplanar $q$ | 0.03850 | 0.04550 | 0.04500 | 1.034237574 | 0.74799 |
| Transverse $q$ | 0.03843 | 0.04541 | 0.04420 | 1.042382355 | 0.74886 |

Finally use $p$ as focus, $w_D=4(0.74799)$ and $w_T=16(0.74886)$. With $(c,d,t_0)=(0.02745,0.03427,0.02980)$ formula (4) is at most $0.779877541<\eta=0.7799$.

For clarity, write the plaquette density with respect to Haar as $e^{2\operatorname{Re}\operatorname{Tr}P}L_0(P)$. The log of the exterior integral has second derivative equal to twice the mean second derivative of $S-\operatorname{Re}\operatorname{Tr}P$ plus a nonnegative variance term. The last estimate gives $(d^2/dt^2)\log L_0(e^{tH}P)|_{0}\ge-2\eta$. The centrality, inversion symmetry and folded comparison in sections 4–5 of [#4871](https://github.com/Greyyy-HJC/PC-141-C11/blob/654809f37c8df14af1dd643b820f9987804a46cb/upper.md) now apply without change. In eigenangles $(r-s,2s,-r-s)$ on $0\le r\le\pi$, $0\le s\le r/3$, put $X=2\cos r\cos s+\cos 2s$. The comparison gives $u\le E_\nu[X/3]$ for the probability density proportional to

$$
\sin^2 r\,(\cos 3s-\cos r)^2 e^{2X-\eta(2r^2+6s^2)}.
$$

With the normalization and error proof of [the earlier quadrature note](https://github.com/Greyyy-HJC/PC-141-C11/blob/654809f37c8df14af1dd643b820f9987804a46cb/quadrature.md), the signed integral at $0.6770$ lies in

$$
[-7687830539907405,-7687828171431616]\,10^{-24}.
$$

Hence $u<0.6770$. At $0.6769$ the signed integral is positive for the same $\eta$. This last check identifies a limit of these fixed parameters.
