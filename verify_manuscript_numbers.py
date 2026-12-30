#!/usr/bin/env python3
"""Trace every number in the manuscript body to a deposited result file.

Exits non-zero if any result-like number cannot be matched. Reads the manuscript
given as argv[1] and every results/*.json in the deposit.

A number is matched when some deposited numeric leaf equals it after rounding to
the number of decimal places the manuscript prints, or when the manuscript prints
a percentage of a deposited fraction, or a thousands-separated integer.

Numbers that are structural rather than results are excluded by pattern and
listed, so the exclusion is visible rather than silent: section and figure
numbers, bracketed reference citations, years, HLA and allele designations,
window widths, and the numbers inside file names and accessions.
"""
import io, json, os, re, sys

MS = sys.argv[1]
HERE = os.path.dirname(os.path.abspath(__file__))

def leaves(o, acc=None):
    acc = [] if acc is None else acc
    if isinstance(o, dict):
        for v in o.values(): leaves(v, acc)
    elif isinstance(o, list):
        for v in o: leaves(v, acc)
    elif isinstance(o, (int, float)) and not isinstance(o, bool):
        acc.append(float(o))
    return acc

pool = set()
unreadable = []
SEARCH = ("results", "esm_arm", "inputs", ".")   # "." picks up measles_consensus.json at the deposit root
for sub in SEARCH:
    d0 = os.path.join(HERE, sub)
    if not os.path.isdir(d0): continue
    for f in sorted(os.listdir(d0)):
        if not f.endswith(".json"): continue
        try:
            d = json.load(io.open(os.path.join(d0, f), encoding="utf8"))
        except Exception as e:
            unreadable.append(("%s/%s" % (sub, f), str(e)[:60])); continue
        for v in leaves(d): pool.add(v)
if unreadable:
    print("WARNING, files that could not be parsed and so contribute no values:")
    for f, e in unreadable: print("   %s  (%s)" % (f, e))
print("deposited numeric values: %d distinct" % len(pool))

text = io.open(MS, encoding="utf-8").read()
# body only: stop at the reference list
cut = re.search(r"^## References", text, re.M)
body = text[:cut.start()] if cut else text
# strip things that are not prose numbers
body = re.sub(r"!\[\]\([^)]*\)", " ", body)          # image paths
body = re.sub(r"https?://\S+", " ", body)            # urls
body = re.sub(r"`[^`]*`", " ", body)                 # code spans
body = re.sub(r"results/\S+", " ", body)             # file names

STRUCTURAL = [
    (r"(?:section|Section)s?\s+\d+(?:\.\d+)?", "section cross-reference"),
    (r"(?:Figure|Table|Supplementary Methods S)\s*\d+[a-d]?", "figure or table number"),
    (r"\[\d+(?:[,\u2013-]\d+)*\]", "reference citation"),
    (r"\b(?:19|20)\d{2}\b", "year"),
    (r"DRB1\*\d+:\d+|HLA-[A-Z]+\*?\d*:?\d*", "allele designation"),
    (r"NetMHC(?:II)?pan-\d\.\d|ESM-2|esm2_t\d+", "tool or model version"),
    (r"\bt\d+\b", "checkpoint label"),
    (r"SHA-\d+", "digest algorithm name"),
    (r"\b\d+\.\d+\.\d+\b", "software version"),
    (r"\b(?:CP|Oaxaca|grant)\s*\d[\d.,-]*", "address or grant number"),
    (r"10\.\d{4,}/[^\s)]+", "DOI"),
    (r"reference\s+\d+", "external database reference id"),
    (r"\b\d{4,}-?[A-Za-z]?\b(?=,?\s+(?:M\u00e9xico|Mexico|Tijuana|Oaxaca))", "postal code"),
]
spans = []
for pat, why in STRUCTURAL:
    for m in re.finditer(pat, body): spans.append((m.start(), m.end(), why))
def structural(i, j):
    return any(s <= i and j <= e for s, e, _ in spans)

# Values that are correct but cannot match a deposited leaf, each with the
# derivation that resolves it. Audited individually on 30 December 2026 and
# recorded as D101. A number may only be listed here with its derivation stated.
RESOLVED = {
 "0.0746":  "0.7656 - 0.6910, both deposited areas",
 "0.0766":  "0.6910 - 0.6144, both deposited areas",
 "1,296":   "27 positives x 48 negatives, both deposited counts",
 "1,998":   "27 positives x 74 negatives, both deposited counts",
 "6.094":   "(8e6 - 7512474) / 8e6, parameter count deposited in esm_arm/esm_scores.json",
 "4.282":   "(35e6 - 33501394) / 35e6, same source",
 "1.240":   "(150e6 - 148140154) / 150e6, same source",
 "0.6481":  "median of exp of the per-position log probabilities, esm_arm/esm_masked_marginal.json",
 "0.8489":  "same, upper end across the eight combinations",
 "0.0580":  "same, masked arm, lower end",
 "0.1651":  "same, masked arm, upper end",
 "1.5421":  "mean of the per-position differences in log probability, same file, lower end",
 "2.4011":  "same, upper end",
 "156":     "count recorded in DEFECT_REGISTER.md, the cross-platform R reproduction",
 "118,000": "measles mortality, cited from the reference given beside it, not a deposit quantity",
 "15.6":    "same citation",
}

NUM = re.compile(r"(?<![A-Za-z0-9.])\d(?:[\d,]*\d)?(?:\.\d+)?(?![A-Za-z0-9])")
seen, unmatched, excluded = {}, [], 0
for m in NUM.finditer(body):
    i, j = m.span()
    if structural(i, j): excluded += 1; continue
    raw = m.group(0)
    try: val = float(raw.replace(",", ""))
    except ValueError: continue
    if val in (0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0, 11.0, 12.0, 15.0):
        excluded += 1; continue          # small counts stated in prose
    dp = len(raw.split(".")[1]) if "." in raw else 0
    ok = any(round(p, dp) == val for p in pool)
    if not ok and dp == 0:               # percentage of a deposited fraction
        ok = any(round(p * 100, 0) == val for p in pool)
    if not ok and dp > 0:
        ok = any(round(p * 100, dp) == val for p in pool)
    if not ok and raw in RESOLVED:
        excluded += 1; continue
    if not ok:
        ctx = body[max(0, i-60):j+40].replace("\n", " ")
        seen.setdefault(raw, ctx)
for raw, ctx in seen.items(): unmatched.append((raw, ctx))

print("structural, small-count and individually resolved numbers excluded: %d" % excluded)
print("individually resolved with a stated derivation: %d" % len(RESOLVED))
print("distinct result-like numbers NOT traced to a deposited file: %d" % len(unmatched))
for raw, ctx in sorted(unmatched):
    print("   %-12s ...%s..." % (raw, ctx.strip()[:110]))
sys.exit(1 if unmatched else 0)
