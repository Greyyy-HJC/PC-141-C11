# PC-141 · Two-sided plaquette bounds in four-dimensional SU(3)

**Version 3.** The [short-period proof and checks](short-periods/README.md) give the proposed interval **[0.4541, 0.6765]** for every integer side $L\ge5$, with a separate upper bound of $0.6770$ for $L=4$ and the same lower bound down to $L=3$. [Proof PDF](short-periods/plaquette-short.pdf) · [Full neighbour comparison](short-periods/all_neighbours.txt)

**Update · 22 December 2026.** The [follow-up proof and checks](followup/README.md) narrow the periodic interval to **[0.4519, 0.6770]**. The original argument follows below. Its [pinned v1 files](https://github.com/Greyyy-HJC/PC-141-C11/tree/654809f37c8df14af1dd643b820f9987804a46cb) remain available.

**Partial result for [YM-C11](https://openrsi.foundation/openrsi-physics/#yang-mills/YM-C11)** · [Proof in PDF](plaquette.pdf) · [Recorded checks](check_output.txt) · [Research log](log.md)

Use periodic hypercubes, normalized Haar measure, one copy of each unoriented elementary square, and density proportional to $\exp(2\sum_p\operatorname{Re}\operatorname{Tr}U_p)$. The defining representation is used throughout. At this coupling ($b=2$, $\beta_W=6$) our proposed bound for all integer sides $L\ge16$ is

$$
0.4500 < E\!\left[\frac{\operatorname{Re}\operatorname{Tr}U_p}{3}\right] < 0.6797.
$$

The closed interval holds in every periodic subsequential limit because the observable is bounded and continuous. The argument uses finite-volume translation and signed coordinate symmetries and does not require uniqueness of the limit. It also gives the independent lower bound $0.4493$ for $L\ge5$.

| Periodic limits | Lower | Upper | Width |
|---|---:|---:|---:|
| Denis Titov [#4309](https://github.com/OpenRSI-Foundation/physics-commons/issues/4309) | 0.4310 | 0.6910 | 0.2600 |
| Denis Titov [#4325](https://github.com/OpenRSI-Foundation/physics-commons/issues/4325) | 0.4468 | 0.6850 | 0.2382 |
| This submission | 0.4500 | 0.6797 | 0.2297 |

The width decreases by $0.0085$ relative to #4325. The requested width of $0.001$ remains open. No conclusion about a continuum mass gap follows.

## What changes the bounds

1. [Conditional mean and upper bound](upper.md). We adapt the variations in [Titov's argument in sections 2–4](https://github.com/DTitovAI/physics-commons-research/blob/f859abe43d6ece0d8308c9e23e08af5c367db674/pc-141-ym-c11-sector/proof.md) to a nonlinear score test on one real coordinate of a column. Applying the variation on the three free sides of a neighbouring square, with extra links around it, bounds its conditional mean matrix by $0.7531$ in operator norm. This lowers the curvature parameter in the eigenangle comparison to $0.7957$.
2. [Lower bound](lower.md). Starting with the [positive transfer operator](https://github.com/DTitovAI/physics-commons-research/blob/41d8d4b0aebd4da886b693c599a63ddd8a18ab7f/pc-141-ym-c11/plaquette.md), we project onto the two internal colour singlets of a three-link path. These projections constrain the vacuum and one-fundamental columns together. The conditional estimates from the upper bound improve the adjacent-slice estimate. We retain the cubic terms and check the resulting inequality directly in characters, with a bound on the omitted tail.
3. [Integral certificate](quadrature.md). A rational product rule with positive weights, verified moment errors, Taylor estimates and outward rounding certifies the sign at $0.6797$.

## Reproduce

From this directory run the following offline with Python 3.10 or later. Only the standard library is used.

```sh
python3 -I check.py
```

[check.py](check.py) passes the certified conditional bounds and curvature from [upper.py](upper.py) to [lower.py](lower.py) and [integral.py](integral.py). The run also checks that increasing each lower threshold by $0.0001$ breaks its fixed certificate and that $0.6796$ reverses the comparison integral's sign. These tests concern this choice of parameters. They do not exclude stronger bounds.

The scripts verify the polynomial inequalities, lattice incidences, finite character estimates, trace identities and integral enclosure. The conditional changes of variables, the positive transfer construction for both parities, the operator projections and the stochastic comparison are written proofs requiring review. The calculation uses analytic inequalities, with no numerical SDP feasibility or reflection-positivity blocks assumed. Prepared with OpenAI Codex.
