# SPDX-License-Identifier: MIT
"""Compare regenerated verification.json / extensions.json with the shipped results.

Every certified value is exact (integers, rationals and algebraic numbers stored as strings or lists; the *_float
fields are conversions of exact rationals), so the comparison is exact equality with no tolerance. Fields that would
record the run rather than the mathematics are excluded at every nesting level before comparing: interpreter or
environment fields ("python", "python_version", "platform", "version", "executable", "environment") and timing fields
("seconds", "time", "elapsed", "runtime"). The current programs print none of these, so in practice the comparison is
byte-for-byte on the parsed JSON; the exclusion keeps the policy explicit for Python 3.12 (Linux CI) and 3.14 (local).
Usage: compare_outputs.py SHIPPED.json NEW.json   Exit 0 when equal, 1 otherwise. No assert (same under python -O).
"""
import json
import sys

EXCLUDED = {"python", "python_version", "platform", "version", "executable", "environment",
            "seconds", "time", "elapsed", "runtime"}


def strip(x):
    if isinstance(x, dict):
        return {k: strip(v) for k, v in x.items() if k not in EXCLUDED}
    if isinstance(x, list):
        return [strip(v) for v in x]
    return x


def main(argv):
    old, new = (strip(json.load(open(p))) for p in argv[1:3])
    if new.get("status") != "PASS":
        print("COMPARISON FAILED: regenerated status is not PASS")
        return 1
    if old != new:
        print("COMPARISON FAILED: certified content differs")
        return 1
    print(f"outputs match: {argv[2]} equals {argv[1]} (exact; interpreter, environment and timing fields excluded)")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
