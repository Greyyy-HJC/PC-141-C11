# Conditional plaquette bounds from a polynomial score test

Use the four-dimensional periodic hypercube with integer side $L\ge16$. Positive links have independent normalized Haar reference measures on $SU(3)$, and reversing a link takes its inverse. In the defining representation write $X_f=\operatorname{Re}\operatorname{Tr}U_f$, $S=\sum_f X_f$, counting each unoriented square once. Give configurations density proportional to $\exp(2S)$. For a fixed square $p$ we obtain

$$
u=E[X_p/3]<0.6797.
$$

The same argument bounds the operator norm of the average of a neighbouring square's matrix given all four links of $p$ by $0.7531$. This second conclusion is used also in [lower.md](lower.md).

We build on Denis Titov's [#4309](https://github.com/OpenRSI-Foundation/physics-commons/issues/4309) and [#4325](https://github.com/OpenRSI-Foundation/physics-commons/issues/4325), in particular the [transported variations, two link families and folded comparison in sections 2–4](https://github.com/DTitovAI/physics-commons-research/blob/f859abe43d6ece0d8308c9e23e08af5c367db674/pc-141-ym-c11-sector/proof.md). The changes here are to test the score with a function of a single real coordinate, use the two families also inside the conditional estimate for a neighbour, and contract the remaining terms according to their actual fixed links. The last integral uses a separate rational quadrature certificate. All decimals in the inequalities are exact.

## 1. A score inequality for a column

Pin any set $B$ of links to arbitrary matrices. Expectations in this section are in the conditional Wilson law on the rest. Let $Q$ be a based oriented square product, $m=\|E Q\|_{\rm op}$. Use the real inner product $-\operatorname{Tr}(H K)$ on traceless anti-Hermitian matrices. For every unit $H$ suppose there is a smooth product-Haar preserving variation on the unpinned links, equal to the identity at zero, with $Q(t)=e^{tH}Q$. Let $D_H$ denote differentiation at zero and $\ell_H=2D_H S$. Suppose the sum over all other faces satisfies

$$
-E\left.\frac{d^2}{dt^2}(S-X_Q)\right|_{t=0}\le C,
\qquad X_Q=\operatorname{Re}\operatorname{Tr} Q.
$$

Differentiating the integral of a test function times the density, with the variation applied to both factors, gives $E[\ell_H f]=-E[D_H f]$. Differentiating the partition function twice gives

$$
E\ell_H^2=-2E\left.\frac{d^2}{dt^2}S\right|_{t=0}\le2(m+C),
$$

since $-H^2$ is positive semidefinite of trace one. These identities use compactness and the invariance for each parameter value.

Choose unit vectors $w,z$ with $E Qw=m z$, and put $Y=Qw$, $x=\operatorname{Re}(z^*Y)$. Complete $z$ to a real orthonormal frame of $\mathbb C^3$ by $u_1,\dots,u_4$ in its complex orthogonal complement and $u_5=iz$. Put $y_j=\operatorname{Re}(u_j^*Y)$. For $1\le j\le4$ use $c_j=1/\sqrt2$ and $H_j=c_j(u_j z^*-z u_j^*)$. For the last coordinate take

$$
c_5=\sqrt{2/3},\qquad H_5=i c_5\big(zz^*-(I-zz^*)/2\big).
$$

These five generators are unit, $D_j x=-c_j y_j$, $D_j y_j=c_j x$ and $A=\sum_j c_j^2=8/3$. In particular $\sum y_j^2=1-x^2$ and $\sum c_j^2 y_j^2\ge(1-x^2)/2$.

Let $T$ be a nonincreasing polynomial on $[-1,1]$. Expand the expectation of $\sum_j(c_j\ell_{H_j}+y_j T(x))^2$. Its cross term is

$$
-2E\left[A x T(x)-T'(x)\sum_j c_j^2 y_j^2\right].
$$

Using $T'\le0$ and the second-moment bound gives

$$
E\left[2xT(x)-\frac38(1-x^2)(T(x)^2+T'(x))\right]\le2(m+C).
\tag{1}
$$

Consequently if $C\le C_0$, $b>0$ and

$$
2xT(x)-\frac38(1-x^2)(T(x)^2+T'(x))-2(x+C_0)-b(x-m_0)\ge0
\tag{2}
$$

throughout $[-1,1]$, we have $m\le m_0$ by $E x=m$.

[upper.py](upper.py) supplies the coefficients and slopes in `ROWS`. It verifies strict positivity of (2) and of $-T'$ using rational Bernstein coefficients after subdivision. In detail, for $x=2v-1$ and power coefficients $a_j$ in $v$, the degree $n$ Bernstein coefficients are $\sum_{j\le i}a_j\binom ij/\binom nj$. The Bernstein basis is nonnegative and sums to one. Repeated midpoint averaging gives the coefficients on each half by the binomial theorem. Both halves must pass and an unresolved test raises an error. The certified pairs are

| Use | $C_0$ | $m_0$ |
|---|---:|---:|
| $M_1$ | $5$ | 0.9017 |
| $M_2$ | $5/2$ | 0.8417 |
| $M_3$ | $5/3$ | 0.8000 |
| $M_4$ | $5/4$ | 0.7688 |
| $N_2$ | 2.021 | 0.8204 |
| $N_3$ | 1.380 | 0.7796 |
| $N_4$ | 1.026 | 0.7471 |
| Neighbour of $p$ | 1.083 | 0.7531 |

## 2. Conditioning on additional links

On a focus square $r$ with $k>0$ free links, let $A_e$ be the original prefix of its oriented walk before edge $e$. On its free edges use

$$
U_e(t)=A_e^{-1} e^{tH/k} A_e U_e.
\tag{3}
$$

Any orientation can serve as the Haar variable. This map preserves product Haar measure by successive translations in path order. Multiplying the factors shows that the based product changes by left multiplication by $e^{tH}$. The other $5k$ touched faces each contain exactly one varied edge. On each, after cyclic rotation and possibly inversion, the absolute second derivative of its real trace is at most $1/k^2$, since the conjugate of $-H^2$ has trace norm one. Thus $C=5/k$ suffices. The first four rows bound the conditional norm for **any** pinning leaving $k$ sides free. Write $M_0=1$. In particular an arc of $k$ consecutive free links has conditional mean of norm at most $M_k$ when the complementary sides are pinned, by removing unitary factors. This includes any one link given all others.

For a sharper bound, condition again on all links of $r$. The conjugated $-H^2$ in each neighbouring term is now fixed, so the first four rows applied to its based face product yield the cost

$$
C(r,B)=\frac1{k^2}\sum_{e\in r\setminus B}
\sum_{\substack{g\ni e\\g\ne r}} M_{|g\setminus(B\cup r)|}.
\tag{4}
$$

Here a face in a set expression denotes its four unoriented edges. Rows $N_k$ will be used only when (4) has been checked against the corresponding ceiling. Both (3) and (4) work with any choice of base and orientation.

## 3. Extending the variation beyond the focus

There are two applications. The first has focus $q$ attached to $p$ along one edge, with $B=p$ pinned and $k=3$. The second has focus $p$, $k=4$, where the central tuple moves as an external parameter of the marginal integral. In both cases use (3) on the $k$ moving sides. For each such side from $x$ to $y$ with signed direction $d$, consider every three-step detour $(z,d,-z)$ from $x$ to $y$ around a square other than the focus. Here $z$ is a signed unit direction perpendicular to $d$.

* In the plane of the focus there is one such detour per side. Vary all three edges, each with weight $a$ (family D).
* In the other two axes there are four choices of $z$ per side. Vary only the middle edge, with weight $b$ (family T).

A varied edge of weight $w$ uses $A^{-1}e^{twH}A U$ with the original product $A$ along the focus prefix followed by its detour prefix. All selected edges are distinct and avoid $B$. The frame paths use only fixed or earlier variables, placing focus edges first, then the detours in path order. This gives a triangular Haar change of variables, also on the outside links alone for each specified central tuple in the second application.

On the square formed by the direct edge and its detour, both paths start in the same frame. The direct edge gets weight $1/k$ and the detour total is $3a$ or $b$. In the trace of the path quotient the two exponentials combine by cyclicity. For the negative expected second derivative the bound is therefore the squared weight difference times a bound on the norm of the conditional mean of that square's product given the focus and $B$. The base can be the tail of the direct edge. Its initial frame is fixed by this conditioning.

Call all other affected squares outside squares. Each avoids the focus edges and the frame of every differentiated link on it.

* For a diagonal Hessian term on an outside square $f$, condition on $B$, the entire focus and the edge's frame path. The matrix inserted in the trace, apart from the squared weight, has trace norm one. Apply (4) to $f$ with these pins.
* For a mixed term, take an **ordered** pair of differentiated edges. Two unit Hilbert–Schmidt matrices appear in the cyclic word, with possible minus signs under reversal. If all four edges are free, the two insertions leave an uninterrupted arc of at least two edges, since the two lengths sum to four. Pin everything except two consecutive edges in such an arc. When only three edges are free, keep any one free edge and pin the rest. In both cases the frames are fixed. The complementary product with two insertions has trace norm at most one by Hilbert–Schmidt Cauchy–Schwarz. The conditional mean of the free arc has norm at most $M_2$ or $M_1$ respectively. No factorization of the link law is used.

Here are the counts. In rows for $q$, $j=1$ if $q$ is transverse to the plane of $p$ and $j=0$ otherwise. The three columns count occurrences by the number of free edges after the specified conditioning, before selecting a shorter arc for a mixed term.

| Focus | Contribution | Two | Three | Four |
|---|---|---:|---:|---:|
| $q$ | Direct vs D | 0 | 3 | 0 |
| $q$ | Direct vs T | $2j$ | $12-2j$ | 0 |
| $q$ | D diagonal | 0 | 2 | 43 |
| $q$ | T diagonal | 0 | $3j$ | $60-3j$ |
| $q$ | D mixed | 0 | 0 | 4 |
| $q$ | T mixed | 0 | $6j$ | $24-6j$ |
| $p$ | Direct vs D | 0 | 4 | 0 |
| $p$ | Direct vs T | 0 | 16 | 0 |
| $p$ | D diagonal | 0 | 0 | 60 |
| $p$ | T diagonal | 0 | 0 | 80 |
| $p$ | D mixed | 0 | 0 | 8 |
| $p$ | T mixed | 0 | 0 | 48 |

There are no mixed terms between D and T on outside squares. For the direct-detour terms at $q$ and all outside diagonals, (4) has the following maxima by number of free sides.

$$
\begin{array}{c|ccc}
k&2&3&4\\ \hline
\max C(r,B)&40417/20000&62017/45000&32817/32000
\end{array}
$$

Thus the respective $N_k$ apply. The direct-detour terms at $p$ will instead use the improved neighbour row.

**How to reproduce the enumeration.** In `upper.py` take $p$ from the origin in directions $(1,2,-1,-2)$. For each selected link generate the six squares through it by translation by every signed perpendicular unit vector. Use unordered endpoint pairs as link keys. Remove the focus and direct-detour squares, then count the hits and ordered pairs on every remaining square. For each diagonal and each direct-detour square compute (4) by a further enumeration through its free edges. Repeat the variation construction for each of the twenty choices of $q$, oriented along its detour, with $p$ fixed. The script checks the paths, incidence, disjointness, counts and ceilings. All visited vertices lie in $[-7,7]^4$, checked at each step. At $L\ge16$ reduction modulo $L$ is injective there and creates no new unit separation. Every local perpendicular direction is generated, including those that cross a periodic boundary. Changing the base on a fixed orientation changes only the focus part of a frame, already included among the pins. Reversal at the same base takes the adjoint of the product, preserving the conditional norm. These observations cover either end of the shared edge and both orientations.

## 4. The two costs

For $q$ use $a=0.04025$, $b=0.04199$. Taking the larger counts for the less contracted terms gives

$$
\begin{aligned}
C_q\le{}&
3N_3(1/3-3a)^2+(10N_3+2N_2)(1/3-b)^2\\
&+(43N_4+2N_3+4M_2)a^2\\
&+(57N_4+3N_3+18M_2+6M_1)b^2\\
={}&13527293093117/12500000000000 < 1.083.
\end{aligned}
$$

By (1)–(2) this proves $\|E[Q\mid p]\|_{\rm op}\le0.7531$ for every pinned tuple of $p$.

Write the density of $P=U_p$ relative to Haar as $e^{2X_p}L_0(P)$. With all four central links specified, the integral over other links of $\exp(2(S-X_p))/Z$ depends only on $P$. Gauge transformations at the other three vertices can set the first three links to the identity. The unweighted product has Haar law. Conjugation at the base and reflection interchanging the two axes give centrality and inversion symmetry of $L_0$. This positive smooth function can be differentiated by moving the tuple according to (3) and changing the integration variables on the outside links as above. The second derivative of the log integral is twice the expected second derivative of $S-X_p$ plus four times the variance of its first derivative.

Now set $a=0.02872$, $b=0.02684$. The bound for the negative expected second derivative of $S-X_p$ is

$$
\begin{aligned}
&0.7531\big[4(1/4-3a)^2+16(1/4-b)^2\big]\\
&\quad +(60N_4+8M_2)a^2+(80N_4+48M_2)b^2\\
&=15539595673/19531250000 < \eta=0.7957 .
\end{aligned}
$$

Dropping the nonnegative variance gives $(d^2/dt^2)\log L_0(e^{tH}P)|_{t=0}\ge-2\eta$ for every unit generator.

## 5. Comparison of the eigenangles

Use eigenangles $(r-s,2s,-r-s)$ ordered with spread at most $2\pi$. The region is $0\le r\le\pi$, $|s|\le r/3$, and inversion followed by permutation folds it to $s\ge0$. The Weyl integration density up to a constant and the real trace are

$$
J=\sin^2 r\,(\cos 3s-\cos r)^2,\qquad X=2\cos r\cos s+\cos 2s.
$$

Indeed the three half-differences are $r,(r-3s)/2,(r+3s)/2$. Let $\nu$ on this triangle have density proportional to $J\exp(2X-\eta(2r^2+6s^2))$. On the entire diagonal plane the function $\log L_0+\eta(2r^2+6s^2)$ is convex by the preceding second derivative bound, since a diagonal increment has squared norm $2(dr)^2+6(ds)^2$. It is separately even by permutations and inversion. Therefore the true density divided by the reference density is nondecreasing in both variables on the triangle.

For completeness the mixed derivative of the log reference density in the interior is

$$
4\sin r\sin s+\frac{6\sin r\sin 3s}{(\cos 3s-\cos r)^2}\ge0 .
$$

As $r$ increases the conditional density ratio for $s$ is increasing on the common support, and the extra support lies to the right. After normalization the density difference thus changes sign at most once, from negative to positive. Conditional means of increasing functions of both variables are increasing in $r$. Two increasing functions have nonnegative covariance under $\nu$, by applying the one-variable covariance inequality first given $r$ and then to the conditional means. That inequality follows by taking two independent copies and multiplying differences. Apply this to the density ratio and $-X$, using $\cos r+2\cos s\ge0$ to check monotonicity. This yields $u\le E_\nu[X/3]$.

Finally [quadrature.md](quadrature.md) proves the error bounds used by [integral.py](integral.py). At $\eta=0.7957$ and $U=0.6797$ the signed integral defined there is enclosed in

$$
[-10999395347193740,-10999392978717951]\cdot10^{-24}.
$$

Its sign gives $E_\nu[X/3]<0.6797$. All estimates are uniform in the size and parity for $L\ge16$, so every periodic subsequential limit satisfies $u\le0.6797$ by bounded continuity.
