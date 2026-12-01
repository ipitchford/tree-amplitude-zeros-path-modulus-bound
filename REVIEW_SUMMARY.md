# Review summary (public)

This candidate was checked by internal AI-assisted review only. It has not been refereed.

## What was done

- A combined Claude review panel in five roles (editor, methodology, domain, perspective, devil's advocate) read the
  first draft and the cited sources. The methodology reviewer recomputed every load-bearing identity exactly; the
  devil's advocate attacked the normalisation, admissibility, connectedness and the matrix identity. No reviewer found
  an error in any stated result.
- The lead made an independent reimplementation of the amplitude directly from Malkoun's definition (high-precision
  arithmetic) and confirmed the headline witnesses, and replayed the shipped programs from a clean copy.
- One revision round, then a re-review of everything that changed and a proof audit of every new or rewritten proof.
  No open correctness issue remained.
- No Astra/Codex (second-model) review took place in this batch.

## Main objections and how they were resolved

| Objection | Resolution |
|---|---|
| The first draft claimed a "sharp degree threshold", but zeros were shown only for maximum degree three | Zeros were proved for every maximum degree from three upwards (Theorem 3.8, with the new exact Lemma 3.6); the statement is now the degree dichotomy of Corollary 5.4 and the word "sharp" was removed |
| The matrix identity was quoted in a form the source does not state | Section 4 now says that Malkoun's proof gives the identity up to complex conjugation, explains why this does not matter for real parts and real matrices, and gives the orientation and sign pattern |
| Positioning against Malkoun's connected-graph question and the trureturing counterexample | The introduction says that Eickhoff's complete-graph zeros already answer the connected-graph question, so no priority is claimed for that; the new point is failure on paths, where the modulus is at least one. trureturing's matrix is identified (our observation) as fifteen disjoint four-vertex paths, and its perturbation device is credited at (4.4) |
| Eickhoff cited at version 1 | Cited and checked at version 2 (20 November 2026), which concerns complete graphs only |
| "Independent of numerical search" | Removed; where search was used (the thirteen-vertex path) it is disclosed |
| Expository gaps (planar paths corollary, derivation of the path bound, embedding argument, hand-checkability of Proposition 3.4, helix derivation) | Each was written out; the planar-path corollary was strengthened to a product bound by a sign induction |
| Readability | A plain introduction (problem, why trees, what was known, what is new, roadmap), a purpose sentence at the start of every section, cleaned notation and four numbered open problems |

## Extensions attempted in the revision round

- Zeros for every maximum degree: done (Theorem 3.8).
- A smaller path violating the real-part bound: a thirteen-vertex rational path (Proposition 6.2); a numerical search
  found nothing with at most twelve vertices (evidence only).
- Caterpillars of maximum degree three: attempted; the path invariant does not extend (the message can leave the cone
  |B| <= |A|). Recorded as Open problem 2.

## Limits of this assurance

No human specialist or editorial peer review; no independent reproduction by an unaffiliated party; no proof-assistant
formalisation; a literature search of limited scope. The universal statements rest on the written proofs; the programs
check finite instances exactly.
