# AI index: Zeros of tree amplitudes and a modulus bound for paths (v0.1.0-candidate)

Machine-oriented map of claims, evidence and limits. Human readers should start with [README.md](README.md) ("What
this is about") and the paper [manuscript.pdf](manuscript.pdf) (source [manuscript.tex](manuscript.tex); Section 1
states the problem, why trees, what was known, what is new and a roadmap; Section 8 describes the exact checks and the
open problems; the AI-use statement is the unnumbered section before the references).
DOI 10.5281/zenodo.24731711 (concept 10.5281/zenodo.24731710).
Status: unrefereed candidate; internal AI-assisted review, an independent reimplementation, a proof audit and exact
computation only.

## Notation

G finite simple graph; admissible placement x: V(G) -> R^3 with distinct endpoints on every edge. Forward spinor z_e of
an edge (unit spinor whose Bloch vector n(z_e) is the edge direction); J z = (-conj z_2, conj z_1); omega(z, w) =
z_1 w_2 - z_2 w_1. Amplitude A_G(x): symmetrise half-edge spinors at each vertex (sum over d! slot orders, no 1/d!),
contract each edge with omega (Malkoun, eqs. (8), (13)). For G = K_n it is a positive multiple of the
Atiyah-Sutcliffe determinant D. Malkoun's conjectures: A (A_G != 0), B (|A_G| >= 1), C (Re A_T >= 1 on trees),
D (a permutation-sum matrix inequality implying C). Message: the two-component vector a finished branch passes to its
parent when vertices are eliminated from the leaves inward. Path invariant: |A|^2 - |B|^2 of the message.

## Claims and where they are proved

| ID | Claim | Location | Status / dependence |
|---|---|---|---|
| CHERRY | Two equal leaves at a vertex give the message m = 2Jz + 4 conj(b) u (real case 4ab z + (2+4b^2) Jz) | Lemma 2.1 | written proof; residual 0 in internal symbolic check |
| ZERO10 | A planar placement of a ten-vertex tree of maximum degree 3, distinct points, has A = 0; the hub permanent of [[3,3,0],[0,3,3],[-3,0,3]] is 27 - 27 = 0; radii 1, sqrt 3, sqrt 7 | Theorem 3.1, (3.2), Table 1 | written proof; exact: `verify.py` original definition (1296 terms, numerator 0 over Z[sqrt 3]) and integer matrix |
| SPLIT | Separated-leaf drawing of the same tree, no crossings: A = 13821/31250 (about 0.44 < 1) | Proposition 3.3, (3.4) | written proof; exact in `verify.py` |
| EMBED11 | An eleven-vertex tree has a zero with no crossing or overlapping edges; root of 2F0 eta^2 + F1 eta + F0 in (-17/500, -33/1000); 55 vertex pairs, 32 nonincident and 13 incident edge pairs certified | Proposition 3.4, (3.11), (3.12) | written proof; exact certificate in `verify_nonoverlap.py` (called by `verify.py`) |
| STAR | Appending k leaves along the parent spinor multiplies A by k!; symmetric small-angle stars multiply by a real lambda >= (13/16) k! | Lemmas 3.5, 3.6 | written proofs; exact checks k = 1..4 and k = 2..6 in `check_extensions.py` |
| EVERYDEG | For every Delta >= 3: zeros on trees of maximum degree Delta, distinct points on 9 + Delta vertices, embedded on 10 + Delta vertices | Corollary 3.7, Theorem 3.8 | written proof; exact for Delta = 3, 4, 5 (12, 13, 14 vertices, numerator 0) in `check_extensions.py` |
| GRAM | Conjecture D fails for an integer positive semidefinite matrix H of rank two from a connected tree (eigenvalues 9, 9; f(H) = 0); also for 40H + I (f = 141379059631752721 < 81^9) | Corollary 4.1, (4.4) | written proof; exact in `verify.py` |
| PATH | Every path, every admissible placement: |A| >= prod_k (r_k + sqrt(1 - r_k + r_k^2)) >= 1, equality iff straight | Lemma 5.1, Theorem 5.2 | written proof (universal; not a finite check) |
| PLANAR | Planar paths have real A >= prod g(r_k) >= 1 | Corollary 5.3 | written proof; 300 random rational planar paths in `check_extensions.py` (evidence only) |
| DICHOT | Among trees, A != 0 for all placements iff maximum degree <= 2 | Corollary 5.4 | from PATH and EVERYDEG |
| HELIX | Fourteen-vertex rational helix: Re A < 0 (exact rational), |A| about 26.2; 4096 terms | Proposition 6.1, (6.4) | written proof; exact in `verify.py` by recurrence and by the definition |
| PATH13 | Thirteen-vertex rational path: Re A about 0.97272 < 1; 2^11 terms; recurrence equals definition | Proposition 6.2 | exact in `check_extensions.py`; found by numerical search (disclosed) |
| SPIDER | Subdivided stars with m >= 5 arms: zeros and modulus violations; rational witnesses -169344/203125 and -1323/520 | Proposition 7.1, (7.3)-(7.7) | written proof; witnesses (7.5) exact in `verify.py` (3840 terms each) |
| NOSMALL | No path with at most twelve vertices and Re A < 1 was found | Section 6 | numerical search only (stated as such); not a claim |

Outside the stated results, `verify.py` also checks a seventeen-edge staircase path from the source bundle
(`staircase_real_part_counterexample`); the manuscript does not discuss it.

## Evidence

- [code/verify.py](code/verify.py) + [code/verify_nonoverlap.py](code/verify_nonoverlap.py) -> [results/verification.json](results/verification.json): ZERO10, SPLIT, EMBED11, GRAM, HELIX, SPIDER witnesses (130 explicit checks).
- [code/check_extensions.py](code/check_extensions.py) -> [results/extensions.json](results/extensions.json): STAR, EVERYDEG (Delta = 3, 4, 5), PATH13, PLANAR sample (337 explicit checks).
- [code/nonoverlap_certificate.md](code/nonoverlap_certificate.md): how the embedding certificate works.
- [tools/compare_outputs.py](tools/compare_outputs.py): exact comparison policy; [REPLAY_RECEIPT.md](REPLAY_RECEIPT.md), [ENVIRONMENT.txt](ENVIRONMENT.txt): release replay; [REVIEW_SUMMARY.md](REVIEW_SUMMARY.md): internal review; [PRIOR_ART.md](PRIOR_ART.md) and [RESEARCH_GATES.json](RESEARCH_GATES.json): positioning, sources and limitation records; [refs.bib](refs.bib): bibliography.

## Credit and limits

- Eickhoff first refuted Conjectures A and B (complete graphs); trureturing first refuted Conjecture D; Malkoun's
  connected-graph real-part question already had a negative answer from Eickhoff's zeros. New here: failure on trees,
  the path modulus theorem, failure of C on paths, the rank-two tree matrix.
- Nothing new about the Atiyah-Sutcliffe complete-graph problem.
- Open: smallest tree with a zero; which trees have |A| >= 1 always (caterpillars open); smallest path with Re A < 1
  (6 to 13 vertices); Conjecture D for rank one or path partitions.
- Universal statements rest on the written proofs; programs check finite instances. No human referee, independent
  reproduction or proof-assistant formalisation. Literature search of limited scope.

## Replay and records

Commands in [README.md](README.md). CI: [.github/workflows/replay.yml](.github/workflows/replay.yml). Hashes:
[MANIFEST.sha256](MANIFEST.sha256). Licences: [LICENSE.md](LICENSE.md); citation: [CITATION.cff](CITATION.cff).
