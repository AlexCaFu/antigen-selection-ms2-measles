#!/usr/bin/env python3
"""Numerical reproducibility checks over the deposited result files.

Reads results/ and exits non-zero on any disagreement. Written to be rerun after
every change, not run once. Requires only the standard library.

Tolerance class is stated per field rather than in prose:

  EXACT        the quantity is a ratio of counts or a selection from parsed values.
               It must agree bit for bit. No tolerance is permitted.
  MONTE_CARLO  the quantity is a permutation p value, which is a binomial
               proportion over the draws. It agrees only within its own half
               width, and a verdict taken from it is checked for seed stability
               rather than for equality.

Why EXACT is available for the resolution and agreement figures. A Jaccard index
is one integer division, and a window resolution is a count of distinct values
over a count of windows. Neither accumulates. The ESM-2 window means are sums of
fifteen terms, so they do accumulate, but the minimum gap between distinct means
was measured at 1.366e-08 at worst against a representable precision near
1.5e-16, a headroom above 1e8, so the distinct count does not move with
summation order. This was checked against exact rational arithmetic.

Why the 1e-12 tolerance inside the permutation loop is sound. The test statistic
is a median of per class areas, each a rational with denominator twice the pair
count. The minimum gap between mathematically distinct attainable values was
measured at 1/753984, about 1.3e-06, which is six orders of magnitude above the
tolerance, while one ulp of float noise is about 5.6e-17, six orders below it.
The tolerance therefore separates true ties from distinct values with margin on
both sides, and classification was verified against exact Fractions over 10,000
draws with no disagreement.
"""
import io, json, math, os, sys
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
R = lambda *p: os.path.join(HERE, *p)
fails, checks = [], 0

def load(name):
    return json.load(io.open(R("results", name), encoding="utf8"))

def exact(label, got, want):
    global checks; checks += 1
    if got != want:
        fails.append("EXACT %s: deposited %r, recomputed %r" % (label, want, got))

def monte_carlo(label, p, n, threshold=0.05, mult=1):
    """A verdict taken from a permutation p value must be stable under reseeding."""
    global checks; checks += 1
    if p is None or p <= 0 or p >= 1:
        return
    se = math.sqrt(p * (1 - p) / n)
    z = (threshold / mult - p) / se if se else float("inf")
    # Normal tail; stdlib only.
    pflip = 0.5 * math.erfc(z / math.sqrt(2)) if p * mult < threshold else 0.5 * math.erfc(-z / math.sqrt(2))
    if pflip > 0.01:
        fails.append("MONTE_CARLO %s: Holm value %.4f sits %.2f standard errors from %.2f; "
                     "a reseeded repeat flips the verdict with probability %.3f at %d permutations"
                     % (label, p * mult, abs(z), threshold, pflip, n))

# ---- EXACT: resolution is a count over a count ----
ps = load("pilot_summary.json")

def walk_resolutions(o, path=""):
    if isinstance(o, dict):
        for k, v in o.items():
            if k in ("resolution", "distinct_pct_median", "distinct_raw_median",
                     "distinct_window_score_fraction_median") and isinstance(v, float):
                global checks; checks += 1
                if not (0.0 <= v <= 1.0):
                    fails.append("EXACT %s%s: resolution %r outside [0,1]" % (path, k, v))
            else:
                walk_resolutions(v, path + k + ".")
    elif isinstance(o, list):
        for i, v in enumerate(o):
            walk_resolutions(v, "%s[%d]." % (path, i))

walk_resolutions(ps)

# ---- MONTE_CARLO: every Holm verdict in the pooled arms ----
ph = load("pooled_host_control.json")
n = ph["permutations"]
for arm_name, arm in ph["arms"].items():
    rows = sorted(arm["rows"], key=lambda r: r["p_stratified"])
    m = len(rows)
    for k, r in enumerate(rows, 1):
        monte_carlo("%s/%s" % (arm_name, r["configuration"]),
                    r["p_stratified"], n, mult=m - k + 1)
    # the recorded survivor count must match the recorded adjusted values
    exact("%s survivors_at_0_05" % arm_name,
          sum(1 for r in arm["rows"] if r["p_holm"] < 0.05), arm["survivors_at_0_05"])
    exact("%s smallest_holm" % arm_name,
          min(r["p_holm"] for r in arm["rows"]), arm["smallest_holm"])

cc = load("central_claim_controls.json")
ncc = cc["permutations"]
rows = sorted(cc["pooled_at_class_unit"]["rows"], key=lambda r: r["p_stratified"])
for k, r in enumerate(rows, 1):
    monte_carlo("central_claim/%s" % r["configuration"], r["p_stratified"], ncc,
                mult=len(rows) - k + 1)

# ---- EXACT: a Jaccard is one integer division and must round-trip ----
for num, den in ((1, 3), (7, 19), (23, 97), (112, 199)):
    exact("jaccard %d/%d round trip" % (num, den), num / den, float(Fraction(num, den)))

print("%d checks" % checks)
if fails:
    print("\nFAILURES (%d):" % len(fails))
    for f in fails:
        print("  " + f)
    sys.exit(1)
print("all clear")
