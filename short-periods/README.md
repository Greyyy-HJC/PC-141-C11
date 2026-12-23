# PC-141 · Plaquette bounds on short periodic lattices

[Proof PDF](plaquette-short.pdf) · [Verification output](check_output.txt) · [All 20 neighbours](all_neighbours.txt) · [SHA-256](SHA256SUMS)

This third version builds on [#5255](https://github.com/OpenRSI-Foundation/physics-commons/issues/5255), the [v2 supplement to #4871](https://github.com/Greyyy-HJC/PC-141-C11/tree/1c241e41d51b4268f385878bf0ee803920f0bf0c/followup). Its proposed interval for every periodic subsequential limit is **[0.4541, 0.6765]**. The width decreases from 0.2251 to 0.2224. [YM-C11](https://openrsi.foundation/openrsi-physics/#yang-mills/YM-C11) asks for 0.001, which remains open.

Use the normalized real trace of a defining plaquette in four-dimensional periodic SU(3) with Wilson coupling 6. The density relative to product Haar probability is proportional to $\exp(2\sum_p\operatorname{Re}\operatorname{Tr}U_p)$, counting each unoriented square once. The proposed finite-volume bounds are strict, including on odd sides.

| Side length | Lower bound | Upper bound | Width |
|---|---:|---:|---:|
| 3 | 0.4541 | Outside the upper argument | — |
| 4 | 0.4541 | 0.6770 | 0.2229 |
| 5 or greater | 0.4541 | 0.6765 | 0.2224 |

The two arguments can be reviewed separately.

* The [lower proof](lower.md) first gives 0.4519 for all sides at least three using the earlier transfer columns and a local conditional estimate. Sections 2–4 then add three fundamental inputs and the aligned part of the four-input space. The key steps are removing the symmetric character before applying the fourth column and computing its norm on each of 16 corner patterns. [The matrix calculation](corners.py) checks the local factors in a second way.
* The [upper proof](torus.md) fixes the links surrounding a connector while keeping the rest of the lattice available for a second variation. Section 2 specifies which links are conditioned on for each pair of insertions. Section 3 counts the extra mixed terms on a side-four torus. At side three some moving links coincide, so the proof stops at side four.

## Reproduction

Run from this directory with Python 3.10 or later. Only the standard library is needed.

```sh
python3 -I check.py
```

The [recorded output](check_output.txt) includes both lower tests, the incidence checks, the signed integral enclosures and the controls that move each endpoint inward by 0.0001. These controls concern the chosen certificates only. To repeat the additional comparison of all 20 attachments with their two symmetry representatives, use `python3 -I check.py --all-neighbours`.

The verifier checks the pinned [v2 files](v2/), reproduces the earlier outputs and then checks the new finite calculations. The conditional and operator inequalities, the transfer argument and the folded comparison remain subject to mathematical review. No continuum or mass-gap conclusion follows.

The [earlier discussion](https://github.com/OpenRSI-Foundation/physics-commons/issues/4871) and Denis Titov’s [#4309](https://github.com/OpenRSI-Foundation/physics-commons/issues/4309) and [#4325](https://github.com/OpenRSI-Foundation/physics-commons/issues/4325) provide the starting arguments. See the [work log](log.md) for scope and provenance.
