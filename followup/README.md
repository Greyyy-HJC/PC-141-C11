# PC-141 · Sharper two-sided bounds for YM-C11

[Proof supplement in PDF](plaquette-next.pdf) · [Pinned baseline](baseline/README.md) · [Verification output](check_output.txt) · [Work log](log.md)

For the normalized defining plaquette in periodic four-dimensional $SU(3)$ at Wilson coupling $\beta_W=6$, the proposed new interval for every subsequential limit is **[0.4519, 0.6770]**. At every integer side $L\ge16$ both inequalities are strict. The action in the exponent is $2\sum_p\operatorname{Re}\operatorname{Tr}U_p$, with one term per unoriented plaquette.

| Source | Lower | Upper | Width |
|---|---:|---:|---:|
| Titov [#4325](https://github.com/OpenRSI-Foundation/physics-commons/issues/4325) | 0.4468 | 0.6850 | 0.2382 |
| [#4871](https://github.com/OpenRSI-Foundation/physics-commons/issues/4871) | 0.4500 | 0.6797 | 0.2297 |
| This follow-up | 0.4519 | 0.6770 | 0.2251 |

The width decreases by 0.0046 relative to #4871. [YM-C11](https://openrsi.foundation/openrsi-physics/#yang-mills/YM-C11) asks for a width of 0.001. This is partial progress.

## New ingredients

* The [lower proof](lower_next.md) keeps the transfer column with two fundamental input edges. It bounds collisions of different inputs producing the same ordered label tuple. [lower_next.py](lower_next.py) checks the fusion counts and 2,449 scalar cases, then verifies the cubic character inequality with its analytic tail.
* The [upper proof](upper_next.md) uses an adjoint single-link inequality, transports generators to both ends of selected links and separately bounds conditional means for the next set of squares. [upper_next.py](upper_next.py) verifies the incidence, exact costs and integral sign. The curvature ceiling decreases from 0.7957 to 0.7799.

## Reproduce

With Python 3.10 or later, run the following from this directory.

~~~sh
python3 -I check.py
~~~

This runs offline with only the standard library. [check.py](check.py) verifies the checksums of the [original pinned materials](https://github.com/Greyyy-HJC/PC-141-C11/tree/654809f37c8df14af1dd643b820f9987804a46cb) included under `baseline/`, repeats their recorded run, then reproduces both improvements and negative controls. With the displayed parameters the lower test fails at 0.4520 and the upper integral has the opposite sign at 0.6769. These checks concern the given certificates only.

The argument uses the finite-volume transfer construction and conditional integration in #4871, which in turn draw on [#4309](https://github.com/OpenRSI-Foundation/physics-commons/issues/4309) and #4325. The bounds use both parities, with no uniqueness assumption. Operator inequalities, changes of variables and stochastic comparison require mathematical review. The calculations give no continuum or mass-gap conclusion. Prepared with OpenAI Codex.
