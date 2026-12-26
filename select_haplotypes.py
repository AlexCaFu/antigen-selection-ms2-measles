# Draw the input sampling axis from DISTINCT haplotypes rather than from records.
#
# The record collections are heavily redundant: haemagglutinin holds 1,023
# distinct sequences among 4,185 records with the commonest haplotype appearing
# 1,209 times, and fusion protein holds 287 among 3,066 with the commonest at
# 690. Drawing records therefore draws the same sequence repeatedly and
# overstates how stable selection is under a change of input. The corrected axis
# draws uniformly from the distinct set.
#
# The record-based draw is retained for comparison, so the size of the confound
# is reported rather than quietly removed.
import hashlib, io, json, os, random, collections

ROOT = os.path.dirname(os.path.abspath(__file__))
SEED = 42
N = 10
SPEC = (("H", "seqs_H.txt", 617), ("F", "seqs_F.txt", 550))

def load(f, modal):
    recs = []
    for line in io.open(os.path.join(ROOT, f), encoding="utf8"):
        p = line.rstrip("\n").split("\t")
        if len(p) >= 3 and len(p[2]) == modal:
            recs.append({"accession": p[0], "genotype": p[1], "seq": p[2]})
    return recs

out = {"generated": "2026-12-26", "seed": SEED, "n_drawn": N,
       "draw_unit": "distinct haplotype, uniform over the distinct set",
       "proteins": {}}
for prot, fn, modal in SPEC:
    recs = load(fn, modal)
    by_seq = collections.OrderedDict()
    for r in recs:
        by_seq.setdefault(r["seq"], []).append(r)
    haps = list(by_seq)
    rng = random.Random(SEED)
    picked = rng.sample(haps, N)
    entries = []
    for s in picked:
        members = by_seq[s]
        entries.append({"accession": members[0]["accession"],
                        "genotype": members[0]["genotype"],
                        "n_records_with_this_haplotype": len(members),
                        "sha256": hashlib.sha256(s.encode()).hexdigest(),
                        "seq": s})
    out["proteins"][prot] = {
        "n_records": len(recs), "n_distinct_haplotypes": len(haps),
        "commonest_haplotype_records": max(len(v) for v in by_seq.values()),
        "sequences": entries}
    print("%s: %d records, %d distinct haplotypes, drew %d distinct at seed %d"
          % (prot, len(recs), len(haps), len(entries), SEED))
    print("    record counts behind each drawn haplotype: %s"
          % [e["n_records_with_this_haplotype"] for e in entries])
    print("    genotypes drawn: %s" % collections.Counter(e["genotype"] for e in entries).most_common())
json.dump(out, io.open(os.path.join(ROOT, "haplotype_sequences.json"), "w", encoding="utf8"), indent=1)
print("\nwritten haplotype_sequences.json")

# what is already cached
have = set()
import glob
for d in ("cache", "cache2"):
    for f in glob.glob(os.path.join(ROOT, d, "*.json")):
        try:
            have.add(json.load(io.open(f, encoding="utf8"))["sequence_sha256"])
        except Exception:
            pass
for prot in out["proteins"]:
    shas = [e["sha256"] for e in out["proteins"][prot]["sequences"]]
    cached = [s for s in shas if s in have]
    print("%s: %d of %d drawn haplotypes already have cached predictions" % (prot, len(cached), len(shas)))
