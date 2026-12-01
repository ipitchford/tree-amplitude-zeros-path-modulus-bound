# Prior art and positioning

This note records how the results relate to earlier work and what was searched. It is a literature check of limited
scope, not a priority claim beyond what is stated. Section 1 of the paper gives the same positioning in prose.

## Earlier work and what it settled

- **Atiyah and Sutcliffe** (Proc. R. Soc. A 458 (2002), arXiv:hep-th/0105179). Atiyah's construction of n
  polynomials from n distinct points, the conjecture that they are linearly independent, and the normalised determinant
  D with the conjectured bound |D| >= 1. Proved for small numbers of points.
- **Malkoun** (J. Geom. Phys. 231 (2027) 105993, arXiv:2508.13472v3). Generalises D to the G-amplitude of any finite
  graph; Conjectures A (nonvanishing), B (|A| >= 1), C (Re A >= 1 on trees) and the matrix Conjecture D, which implies C.
  Proves C for stars and for paths with at most five vertices; random simulations found no violation of Re A >= 1 on
  connected graphs with at most six vertices; shows the real-part bound fails on some disconnected graphs and asks
  about connected graphs (Section 6). Conjecture D was first posed on MathOverflow (question 480580).
- **Eickhoff** (arXiv:2610.33090, version 2 of 20 November 2026). Singular Atiyah configurations of distinct points,
  including planar ones. Since the complete-graph amplitude is a positive multiple of D, this is the first refutation of
  Conjectures A and B (for complete graphs), and it already answers Malkoun's connected-graph question negatively. No
  priority is claimed here for any of this. Version 2 concerns complete graphs only.
- **trureturing** (online research dossier, last changed 26 October 2026, and proof blueprint). First refutation of
  Conjecture D, by a complex block-diagonal matrix of order 45 and rank 30. The observation that its blocks are the
  matrices of fifteen disjoint four-vertex paths is ours; the dossier leaves the real and rank-two cases open. The
  perturbation device used at (4.4) is credited to it.

## What is new here (within the searches below)

1. Zeros of the amplitude on trees: a ten-vertex planar zero, an eleven-vertex zero without crossings, zeros for every
   maximum degree from three upwards. Hence A, B and C fail on trees.
2. The modulus bound |A| >= 1 for every path in every placement, with a turning-angle product bound and equality only
   for straight paths; the degree dichotomy among trees.
3. Failure of the real-part bound on paths (thirteen-vertex path; fourteen-vertex helix with negative real part), where
   the modulus cannot be small.
4. Conjecture D fails for a real integer positive semidefinite matrix of rank two from a connected tree.
5. Method: elimination of leaves by two-component messages and a monotone indefinite form |A|^2 - |B|^2 along paths
   (a transfer-matrix argument). The transfer-matrix idea itself is standard; its use for these amplitudes was not
   found in the searches.

## Searches and sources (25 November 2026)

- arXiv: Malkoun's preprint and its versions; works on Atiyah configurations and the Atiyah-Sutcliffe conjectures,
  including Eickhoff (versions 1 and 2) and Liu, arXiv:2608.16693 (Atiyah's Minkowski-space conjecture; cites Malkoun,
  contains no tree results, not cited in the paper).
- Crossref records for Atiyah-Sutcliffe and the journal version of Malkoun.
- MathOverflow question 480580; the trureturing dossier and blueprint pages.
- The Evidence Press corpus: no earlier release on Atiyah configurations, Malkoun amplitudes or spinor tree
  contractions.
- Every cited work was read: Atiyah-Sutcliffe (arXiv version), Malkoun (arXiv v3, Sections 2-6), Eickhoff (v2),
  the MathOverflow question and both trureturing pages.

Marcus's and Lieb's permanent inequalities are named in the paper only as tools inside Malkoun's proofs. Nothing in
this paper depends on them, so they are not cited separately.
