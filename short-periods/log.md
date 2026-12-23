# YM-C11 · Research record for v3

The research times below are UTC on 22 December 2026. This is a summary of work assisted by OpenAI Codex (GPT-6). A full session export is not included.

* Around 22:00, examined the [catalogue review](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/42fcfa4282a5707f03acda3c5ed0171fe33cdd71/data/commons/p/7.json) for issue 4871 under PC-000141. Its comparison with #4325 raised a finite-volume question for sides 5 through 15. Extracted the complete followup directory at commit 1c241e41d51b4268f385878bf0ee803920f0bf0c and verified its manifest.
* 22:01–22:05. Replayed the pinned checks. Replaced the large-volume geometry by signed coordinate steps on each short torus. The upper argument needed extra coplanar terms at side four. The same motion fails at side three because opposite detours can share their middle link. The elementary lower calculation only uses faces incident to individual links and survives at side three.
* 22:05–22:08. Used exact transfer weights after exploratory parameter searches. Retained all three-input routes and separated the aligned four-input space by its corner representations. Checked the two cases of the conditional factorization by fixing all other edges of the isolated connector’s incident faces. Enumerated all 20 attached squares at every side from 4 through 15 and in lifted coordinates. Incidence counts and rational costs agreed within each family.
* 22:08–22:10. Checked the corner Gram matrices directly with tensor projectors and matrix units. Repeated both signed integrals with the threshold lowered by 0.0001 and both lower calculations with the threshold raised by 0.0001. The stricter tests failed as expected. Internal review covered the scalar cancellation, orthogonal ranges, partial pinning and short-period exceptions.

During preparation for submission on 23 December UTC, we clarified the distinction between rational decimal parameters and individual corner factors, specified which occupied input links give a different label, and reran the [full neighbour comparison](all_neighbours.txt) from a fresh extraction. The verifier and numerical parameters were unchanged.

The executable checks use the Python standard library. The analytic arguments require independent review. The [v2 supplement](https://github.com/OpenRSI-Foundation/physics-commons/issues/5255) has its own submission.
