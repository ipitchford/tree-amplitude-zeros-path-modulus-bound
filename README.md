# Zeros of tree amplitudes and a modulus bound for paths

*Malkoun's tree conjectures fail from maximum degree three, while every path keeps amplitude of modulus at least one.*

Version 0.1.0-candidate. DOI [10.5281/zenodo.24731711](https://doi.org/10.5281/zenodo.24731711) (all versions:
[10.5281/zenodo.24731710](https://doi.org/10.5281/zenodo.24731710)). Release page:
<https://evidencepress.org/releases/tree-amplitude-zeros-path-modulus-bound/>.
Author: Anonymous. Text CC0-1.0, code MIT (see [LICENSE.md](LICENSE.md)).

**Status: unrefereed research candidate.** The proofs and computations were checked by internal AI-assisted review,
an independent reimplementation of the definition and exact computational checks. This is not peer review,
independent reproduction or formal verification.

## What this is about

Take n distinct points in space. From each point, look towards all the others and record the directions. Around 2001
Michael Atiyah turned these directions into n polynomials and conjectured that they can never be linearly dependent,
whatever the points. If true, this would give an explicit, elementary construction that physicists wanted, connected
with the spin-statistics question studied by Berry and Robbins. Atiyah and Sutcliffe sharpened the conjecture into an
inequality for a normalised determinant. It was proved for small numbers of points and stayed open for decades; in
October 2026 Eickhoff found configurations of distinct points where it fails.

Malkoun generalised the construction from "all pairs of points" to the edges of any network (graph). Each edge
direction becomes a small complex vector (a spinor); the spinors are combined at every vertex and paired along every
edge, giving one complex number, the **amplitude**. For the complete graph it is Atiyah's determinant again. Malkoun
conjectured that the amplitude is never zero (A), that its size is at least one (B) and, for trees (networks without
loops), that its real part is at least one (C). He proved the tree version for stars and for paths of up to five
points. Trees looked like the safe class: their edge directions can be chosen freely.

## What is new

1. **Trees can have amplitude exactly zero.** A ten-point tree with three branches of two leaves each, all in one
   plane, cancels exactly: after the leaves are eliminated, the amplitude is a 3x3 permanent whose two surviving
   products are 27 and -27 (Theorem 3.1). An eleven-point variant has no crossing or overlapping edges
   (Proposition 3.4), and there are such zeros for every maximum degree from three upwards (Theorem 3.8).
2. **Paths can never get small.** For every path, of any length and in any position, the amplitude has size at least
   one, and more the more the path turns; it equals one only for a straight path (Theorem 5.2). So among trees,
   "never zero for every placement" holds exactly when no point has more than two neighbours (Corollary 5.4).
3. **Size and direction separate.** Planar paths have real amplitude at least one (Corollary 5.3), but a path that
   leaves the plane can rotate its amplitude: the real part is about 0.973 on a thirteen-point path (Proposition 6.2)
   and negative on a fourteen-point helix (Proposition 6.1), whose amplitude has size about 26.
4. **A matrix consequence.** Malkoun's matrix inequality (Conjecture D) fails for a simple whole-number matrix of rank
   two built from a tree (Corollary 4.1).

**Idea of the proof.** Evaluate the amplitude from the leaves inwards: each finished branch hands a two-component
"message" to its parent. Two equal leaves make a simple message, and the three messages at the root cancel in pairs.
Along a path the message is updated by a 2x2 matrix that can only increase an indefinite "energy" |A|^2 - |B|^2,
which starts at one; that gives the floor of one on paths.

## Limits and credit

- The zeros concern Malkoun's generalisation on trees. They say nothing new about Atiyah's original complete-graph
  problem, which Eickhoff settled.
- The first refutation of Malkoun's unrestricted Conjectures A and B is Eickhoff's. Conjecture D was first refuted by
  the trureturing project. Malkoun's question whether the real-part bound holds for connected graphs already had a
  negative answer from Eickhoff's complete-graph zeros; the point here is that it fails even on paths, where the size
  cannot be small.
- Open: the smallest tree with a zero (ten points here); which trees always have size at least one (paths and stars
  do; caterpillars are open); the smallest path whose real part dips below one (between six and thirteen points; a
  numerical search suggests thirteen). See Section 8 of the paper.

## Contents

| Path | What it is |
|---|---|
| `manuscript.pdf`, `manuscript.tex` | The paper (14 pages; pdflatex twice, reads `figures/*.pdf`) |
| `figures/` | Figure 1 (ten-vertex configurations) and Figure 2 (five-arm family), PDF and PNG |
| `code/verify.py` | Main exact checker (Python standard library): the ten-vertex zero from the original definition (1296 terms over Z[sqrt 3]) and through the integer matrix of Corollary 4.1; the rational witnesses (7.5); the helix by recurrence and by the definition; the separated-leaf value 13821/31250; the embedding certificate |
| `code/verify_nonoverlap.py` | Exact embedding certificate for the eleven-vertex zero (imported by `verify.py`; also runs alone) |
| `code/check_extensions.py` | Lemma 3.5, the zeros of Theorem 3.8 for maximum degree 3, 4, 5, Lemma 3.6 for k = 2..6, the thirteen-vertex path, 300 random rational planar paths |
| `code/nonoverlap_certificate.md` | Plain description of the embedding certificate |
| `code/make_figures.py` | Optional: regenerates the figures (NumPy, Matplotlib) |
| `results/verification.json`, `results/extensions.json` | Shipped outputs (status PASS; 130 and 337 explicit checks) |
| `tools/compare_outputs.py` | Exact output comparison used in CI |
| `AI_INDEX.md` | Claim-by-claim map for machine readers |
| `PRIOR_ART.md`, `RESEARCH_GATES.json` | Positioning, searches, sources read and limitation triage |
| `REVIEW_SUMMARY.md` | Internal review: objections and how they were resolved |
| `REPLAY_RECEIPT.md`, `ENVIRONMENT.txt` | Release replay and comparison policy |
| `refs.bib`, `CITATION.cff`, `.zenodo.json`, `LICENSE.md`, `MANIFEST.sha256` | Bibliography, citation, archive metadata, licences, SHA-256 sums |

`verify.py` also checks a seventeen-edge "staircase" path inherited from the source bundle
(`staircase_real_part_counterexample` in the output). The manuscript does not discuss it; it is a further path whose
real part is below one and plays no part in any stated result.

## Replay

Standard library only (Python 3.12 or later). From the package root:

```sh
python3 -E -s -B -O code/verify.py > out-verification.json      # imports its sibling module, so not -I
python3 -I -B -O code/check_extensions.py --output out-extensions.json
python3 -I -B -O code/verify_nonoverlap.py                         # prints the certificate; status PASS
python3 -I -B -O tools/compare_outputs.py results/verification.json out-verification.json
python3 -I -B -O tools/compare_outputs.py results/extensions.json out-extensions.json
```

Each program exits 0 and prints status PASS; any failed check makes it print status FAIL and exit 1 (explicit checks,
no `assert`, so `-O` changes nothing). Both outputs are deterministic and exact, and must equal the shipped files;
interpreter, environment and timing fields would be excluded from the comparison, but the programs print none. There is
no numerical tolerance: the `*_float` fields are conversions of exact rationals. Seconds on one CPU. CI
([.github/workflows/replay.yml](.github/workflows/replay.yml)) runs these on Linux with Python 3.12, plus negative
controls. Optional figures: `python3 -I -B code/make_figures.py` with `numpy==2.3.5` and `matplotlib==3.10.8`.

## Citation

Anonymous (2026). *Zeros of tree amplitudes and a modulus bound for paths* (version 0.1.0-candidate). Zenodo.
https://doi.org/10.5281/zenodo.24731711
