# Replay receipt (release 0.1.0-candidate, 1 December 2026)

Replayed by the Evidence Press publication agent from a fresh copy of the approved candidate (before the DOI line was
added to the title page; code and results are byte-identical to the shipped files), working directory = package root,
on one CPU of a macOS arm64 host. Environment and comparison policy: `ENVIRONMENT.txt`.

| Run | Interpreter (printed in the run) | Exit | Comparison with `results/` |
|---|---|---|---|
| `python3.12 -E -s -B -O code/verify.py > out/verification.json` | CPython 3.12.11 | 0 | byte-identical (status PASS, 130 explicit checks) |
| `python3.12 -I -B -O code/check_extensions.py --output out/extensions.json` | CPython 3.12.11 | 0 | byte-identical (status PASS, 337 explicit checks) |
| `python3.12 -I -B -O code/verify_nonoverlap.py` | CPython 3.12.11 | 0 | prints the embedding certificate, status PASS |
| the first two again with `python3.14` | CPython 3.14.7 | 0 | byte-identical |

Negative controls (copies of the programs, each with one exact change; run under `-O`):

| Change | Result |
|---|---|
| `verify.py` line 176: in the full original-definition sum, the second leaf of each branch uses the spinor u[(j+1) mod 3] instead of u[j] (another unit spinor of the same norm) | exit 1, `The original amplitude numerator is not zero` |
| `check_extensions.py`: the leaves appended for maximum degree Delta use spinor u[1] instead of u[0] | exit 1, `amplitude numerator not zero for Delta=3` |
| `tools/compare_outputs.py`: one digit appended to the exact real part of the thirteen-vertex path in `extensions.json` | exit 1, `COMPARISON FAILED` (also run in CI) |

Every certified value is exact and the comparison has no tolerance, so each perturbation is larger than any tolerance
in use. This is a producer replay, not independent reproduction. The optional figure script was not rerun; the shipped
figures are the approved ones.
