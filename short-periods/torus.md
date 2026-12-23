# A finite-torus certificate for the plaquette upper bound

On a four-dimensional periodic hypercube of side $L$ use normalized Haar measure on each positive link of $SU(3)$, the inverse on its reverse, and density proportional to $\exp(2S)$, where $S=\sum_f\operatorname{Re}\operatorname{Tr}U_f$ counts each unoriented elementary square once in the defining representation. For any fixed square $p$ we obtain

$$
u=E[\operatorname{Re}\operatorname{Tr}U_p/3]
<\begin{cases}
0.6770 & L=4,\\
0.6765 & L\ge5.
\end{cases}
$$

This sharpens the [two-ended argument](v2/upper_next.md) and removes its $L\ge16$ restriction. A new separation of one connector from the rest of the lattice improves two mixed terms. The arithmetic and incidence checks in [torus.py](torus.py) run separately modulo every $L=4,\ldots,15$, and once in lifted coordinates for $L\ge16$. No limit argument enters these finite-volume inequalities. Bounded continuity gives the closed upper bound $0.6765$ for every periodic subsequential limit.

## 1. Inputs from the earlier proof

We use [the single-column inequalities of #4871](v2/baseline/upper.md) and [the two-ended variation](v2/upper_next.md), with the same notation. Pinning means conditioning on specified link matrices. A square with $j$ free links has conditional mean of operator norm at most $M_j$, where

$$
(M_0,M_1,M_2,M_3,M_4)=(1,0.9017,0.8417,0.8000,0.7688).
$$

For clarity, these basic bounds only require six incident squares per link and that distinct squares through a link share no other link. On each side $L\ge4$ a given link has two signed transverse offsets in each of three other axes. The resulting six squares have pairwise intersection exactly that link. This can also be checked by the modular routine `faces`. Thus the transported motion of the $j>0$ free sides gives the same score cost $5/j$. For a general bound $C$ on the negative expected second derivative of the other face terms, we use the eight certified affine bounds

$$
B(C)=\min_i\{m_i+2(C-c_i)/b_i\}.
$$

The frozen [polynomial routine](v2/baseline/upper.py) verifies the underlying inequalities and derivative signs. The proof for a single connector $V$ given all other links gives $\|E[\operatorname{Ad}_V K]\|_{\rm HS}\le A=0.8021$ for any unit traceless anti-Hermitian $K$, since $12M_1/(12M_1+6)<A^2$. This uses only the same six incident squares.

Use a focus with $k$ moving sides of weight $r=1/k$. Its oriented product changes by left multiplication by $e^{tH}$ for a unit generator $H$. The two applications are a neighbour $q$ of $p$ with $p$ pinned ($k=3$), and $p$ moving as an external parameter of the marginal integral ($k=4$). Each moving side has one other coplanar square (D) and four transverse ones (T). Write the detour around each as $VWZ$. Formula (3) of the two-ended proof puts weight $c$ at each terminal link of D (family C), and half of $d$ at each end of its middle link. For T there are no terminal motions and the middle link receives half of $t_0$ at each end. Each middle insertion is transported through a single connector, $V$ or $Z$. In a direct-detour square cyclicity reduces the derivative to the signed weight $r-2c-d$ for D and $r-t_0$ for T.

For later use, let $R(f,D_1)$ be the auxiliary bound of section 4 of that proof on the norm of the mean matrix of $f$ given the pins $D_1$. The routine `aux` reconstructs this bound on the actual torus. It varies the free sides of $f$ equally and uses the earlier one-sided weights $(c',d',c')$ on coplanar detours and $(0,t',0)$ on transverse detours, discarding all three extra motions of a detour if a selected link is pinned. For $k=2,3,4$ the triples $(c',d',t')$ are respectively $(0.054,0.064,0.064)$, $(0.038,0.045,0.044)$ and $(0.027,0.033,0.029)$. For every other touched square $h$ use $j=|h\setminus(D_1\cup f)|$. Direct-detour and outside diagonal terms cost $M_j$ times the squared weight difference or squared insertion weight, respectively. Ordered mixed terms on outside squares cost $M_2$ times the weight product if $j=4$ and $M_1$ times it otherwise. This follows by keeping a consecutive free arc between the two insertions and pinning the rest. The frame exclusions needed for this step are verified below. Applying $B$ to the sum of these costs gives $R$. A cyclic change of base alters only the focus portion of each frame, already conditioned on. Reversal at the same base takes the adjoint. Thus this bound works at every required base and orientation.

## 2. Separating a connector from the exterior

For an unoriented link $e$ let $S_e$ be the union of the edge sets of its six incident squares, including $e$ itself. If $S_e\setminus\{e\}$ is pinned, the link $e$ is independent of the entire unpinned exterior under the conditional law. Indeed every term of the action involving $e$ then depends only on $e$ and on fixed parameters. Extra exterior pins preserve this factorization. When estimating an expectation in the exterior we can therefore additionally pin $e$ to any value. This accounts for the inclusion of all of $S_e$ in the formulas below.

Consider an outside square $f$ of the two-ended variation. Let $D_0$ contain the focus and all earlier pins. A pair of insertions in its trace has Hilbert–Schmidt unit generators attached at vertices $x,y$ of $f$. If $x=y$, fix their extra connectors, if present, and use $R(f,D_0\cup\{\text{connectors}\})$. The product of generators has trace norm at most one. Otherwise both insertions use distinct connectors $v,w$ outside $f$. The following two estimates supplement the basic arc bound. Every application conditions on an actual set of links and then averages the uniform bound.

**Adjacent vertices.** Choose the connector $v$ at $x$ if it is free. The two edges $I$ of $f$ not incident to $x$ are consecutive in the longer segment between $x,y$. Set

$$
D_1=D_0\cup S_v\cup(f\setminus I)\cup\{v,w\}.
$$

Use the estimate only if $I\cap D_1=\varnothing$. Condition on $D_1\setminus\{v\}$. The generator transported through $v$ has mean of Hilbert–Schmidt norm at most $A$ and is independent of the exterior. The arc $I$ has mean of operator norm at most $R(f,D_1)$ because the other two sides are fixed unitaries. The second generator is fixed, so Hilbert–Schmidt Cauchy–Schwarz gives the cost

$$
A R(f,D_1).
$$

The earlier calculation pinned every link outside $I$ and $v$, giving only $A M_2$. The improvement comes from leaving the exterior available for the auxiliary variation. We test both endpoint choices.

**Opposite vertices.** If $v,w$ are free and $w\notin S_v$, set $D_1=D_0\cup S_v\cup f$ and condition on $D_1\setminus\{v\}$. The first generator again contributes $A$. For the second, in the exterior given $D_1$ the score covariance for left translation of $w$ is bounded above by $s I$ with

$$
s=2\sum_{h\ni w} M_{|h\setminus D_1|}.
$$

Indeed each incident square can be based with $w$ first and the insertion of $-H^2$ has trace norm one. The elementary conditional bound on its mean matrix applies with exactly these pins. Repeating the adjoint argument of section 1 of the two-ended proof gives $6\|\mu\|_{\rm HS}^2\le s(1-\|\mu\|_{\rm HS}^2)$ for the mean transported generator $\mu$. Hence the pair costs at most $A\sqrt{s/(s+6)}$. The code rounds the square root upward to a multiple of $10^{-7}$ by integer square root and rechecks the squared inequality. Both choices of which connector to isolate are tested.

For each noncoincident pair we also have the basic bound $M_2$ with four free sides or $M_1$ with three, by fixing the connectors and all sides outside a free arc. The code may use the minimum of applicable uniform estimates.

## 3. Modular incidences

The origin square runs in signed directions $(1,2,-1,-2)$. The routine `step` reduces each coordinate modulo $L$ immediately after a unit step. A link is keyed by its unordered endpoint pair, which identifies a unique unoriented link when $L\ge4$. The directed traversal is retained for constructing paths and insertion vertices. The code generates the full six-face star of each moving link and forms all edge sets **after** reduction. Neither the absence of extra mixed terms nor independence of any connector is inferred from the lifted picture.

There are four coplanar and sixteen transverse neighbours of $p$. The checker verifies the orbit of each representative under coordinate swaps within the first and last pairs of axes and independent reflections, using $x_i\mapsto1-x_i$ in the focus plane and $x_i\mapsto-x_i$ in the transverse axes. These maps preserve the central square and cover every member of each family. The entire variation on the representative can be transported by the same symmetry, for arbitrary fixed central tuples. Starting at the other endpoint of the shared edge only changes which focus edges occur in the frame prefixes. All estimates already pin the whole focus when evaluating the other faces.

For the two-ended motion and every auxiliary motion, `layers` checks distinctness of selected edges, exclusion of pins, completeness of the incident face list, exact membership in each direct-detour square, and disjointness of every outside square from the focus edges. The auxiliary code checks the original detour prefixes are triangular and avoid the outside square in every differentiated occurrence. In the two-ended case focus variables come first, then moving terminal links, then middle links. The only additional moving frame variables are terminal links. This ensures Haar preservation and validates use of the original frames in differentiating the parameterized map. The checker verifies that the connectors of every ordered insertion pair avoid its outside square.

The following counts expose the change at $L=4$. Write $\delta=1$ at $L=4$ and zero otherwise, and $j=1$ for a transverse $q$ and zero for a coplanar $q$. The counts include a factor $1/2$ per middle insertion, before multiplying by the family weight squared. The adjacent and opposite columns record where the separation test is available. The last column has only the basic arc estimate.

| Focus and family | Coincident | Adjacent | Opposite | Arc only |
|---|---:|---:|---:|---:|
| $p$, C | 48 | 0 | 0 | 0 |
| $p$, D | 10 | $10+2\delta$ | $2\delta$ | 0 |
| $p$, T | 48 | 64 | 16 | 0 |
| $q$, C | 34 | 0 | 0 | 0 |
| $q$, D | $15/2$ | $(15+\delta(1+j))/2$ | $\delta$ | $\delta(1-j)/2$ |
| $q$, T | 34 | $42-9j/2$ | $8-2j$ | $13j/2$ |

The actual conditional costs are computed individually. Even when these counts agree, the auxiliary pin sets can yield different costs at $L=5$ and $6$. For $L\ge16$ the additional lifted run checks that every generated coordinate stays in $[-7,7]$, on which periodic reduction is injective and introduces no extra unit separation. All signed perpendicular directions are generated. The argument consequently covers every integer side $L\ge4$. At $L=3$ two opposite coplanar detours can have the same middle link, and this construction does not apply as stated.

## 4. Exact ceilings and sign checks

For $q$ use $R$ on every direct-detour square, with $p$ and $q$ pinned. For $p$ use the resulting conditional neighbour bounds. Combine the terms by formula (4) of the two-ended proof. The following are the weights and outward cost ceilings.

| Side | Focus | $c$ | $d$ | $t_0$ | Cost at most | Conditional norm at most |
|---|---|---:|---:|---:|---:|---:|
| 4 | Coplanar $q$ | 0.03907 | 0.04158 | 0.04600 | 1.033697751 | 0.74793 |
| 4 | Transverse $q$ | 0.03890 | 0.04192 | 0.04507 | 1.042062800 | 0.74883 |
| 4 | $p$ | 0.02797 | 0.03018 | 0.03049 | 0.780082688 | — |
| $\ge5$ | Coplanar $q$ | 0.03837 | 0.04649 | 0.04601 | 1.030628445 | 0.74760 |
| $\ge5$ | Transverse $q$ | 0.03830 | 0.04641 | 0.04506 | 1.039204945 | 0.74852 |
| $\ge5$ | $p$ | 0.02735 | 0.03501 | 0.03048 | 0.777085676 | — |

These imply exterior log-density curvature lower bounds $-2\eta$ with $\eta=0.78014$ at $L=4$ and $\eta=0.7771$ for $L\ge5$. As in [the original folded comparison](v2/baseline/upper.md), the variance term in the second log derivative is nonnegative. Centrality and inversion symmetry follow from site gauge transformations and reflection also on these tori. The comparison and the [outward integral proof](v2/baseline/quadrature.md) therefore apply unchanged. The signed integrals in that normalization, in units of $10^{-24}$, lie in

$$
\begin{aligned}
[-1371125263017225,-1371122894541436]&\quad(L=4,\ U=0.6770),\\
[-4531383185548735,-4531380817072945]&\quad(L\ge5,\ U=0.6765).
\end{aligned}
$$

Both are strictly negative, proving the asserted upper bounds. With the same respective curvature ceilings, the signed integrals at $0.6769$ and $0.6764$ are positive. These controls test the chosen parameters only. Run `python3 -I torus.py` for the exact checks.
