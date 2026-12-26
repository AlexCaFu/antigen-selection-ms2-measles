# The input sampling axis computed two ways, so the confound is measured rather
# than removed.
#
#   record draw     ten records drawn at random from the collection, which is
#                   what the first analysis did. The collections are redundant,
#                   so this draws the same haplotype repeatedly.
#   haplotype draw  ten sequences drawn uniformly from the distinct set.
#
# Each is reported at window level and at residue level, because overlapping
# windows at stride one make the window-level Jaccard index partly a measure of
# the unit of comparison.
import io, json, os, statistics, sys
from itertools import combinations
import decomposition as D

ROOT = os.path.dirname(os.path.abspath(__file__))

def residues(starts, width):
    out = set()
    for s in starts:
        out.update(range(s, s + width))
    return out

def jac(a, b):
    A, B = set(a), set(b)
    return len(A & B) / len(A | B) if (A | B) else float("nan")

def draw_shas(path, prot):
    d = json.load(io.open(os.path.join(ROOT, path), encoding="utf8"))
    block = d["proteins"][prot] if "proteins" in d else d[prot]
    shas, meta = [], []
    for e in block["sequences"]:
        if e["sha256"] not in shas:
            shas.append(e["sha256"])
            meta.append({"accession": e["accession"], "genotype": e.get("genotype"),
                         "n_records": e.get("n_records_with_this_haplotype")})
    return shas, meta

def axis(cachedir, want_len, rank_col, shas, width):
    by = {}
    for d, b in D.responses(cachedir):
        if d["sequence_sha256"] in shas:
            pc, _ = D.rows(b, want_len, rank_col)
            by.setdefault(d["sequence_sha256"], {})[d["allele_requested"]] = pc
    complete = {s: t for s, t in by.items() if len(t) == 27}
    sels = {}
    for sha, tabs in complete.items():
        al = sorted(tabs)
        st = sorted(set.intersection(*[set(tabs[a]) for a in al]))
        sels[sha] = D.seltop({s: min(tabs[a][s] for a in al) for s in st})
    if len(sels) < 2:
        return {"n_complete": len(sels), "n_requested": len(shas), "status": "incomplete"}
    w = [jac(sels[a], sels[b]) for a, b in combinations(sorted(sels), 2)]
    r = [jac(residues(sels[a], width), residues(sels[b], width))
         for a, b in combinations(sorted(sels), 2)]
    return {"n_complete": len(sels), "n_requested": len(shas), "status": "complete" if len(sels) == len(shas) else "partial",
            "pairs": len(w),
            "window_median": statistics.median(w), "window_min": min(w), "window_max": max(w),
            "residue_median": statistics.median(r), "residue_min": min(r), "residue_max": max(r),
            "selected_sizes": sorted(len(v) for v in sels.values())}

ARMS = (("classI", "cache", 9, "percentile_rank", 9), ("classII", "cache2", 15, "rank", 15))
DRAWS = (("record", "sampled_sequences.json"), ("haplotype", "haplotype_sequences.json"))
out = {"generated": "2026-12-26", "k": 20, "arms": {}}
for arm, cachedir, want_len, rank_col, width in ARMS:
    out["arms"][arm] = {}
    for prot in ("H", "F"):
        out["arms"][arm][prot] = {}
        for dname, path in DRAWS:
            if not os.path.exists(os.path.join(ROOT, path)):
                continue
            shas, meta = draw_shas(path, prot)
            res = axis(cachedir, want_len, rank_col, shas, width)
            res["draw_unit"] = dname
            res["records_behind_each"] = [m["n_records"] for m in meta]
            out["arms"][arm][prot][dname] = res
json.dump(out, io.open(os.path.join(ROOT, "results", "sampling_comparison.json"), "w", encoding="utf8"), indent=1)

print("%-9s %-2s %-10s %-9s %-9s %-9s %s" % ("arm", "pr", "draw", "complete", "windowJ", "residueJ", "status"))
for arm in out["arms"]:
    for prot in ("H", "F"):
        for dname in ("record", "haplotype"):
            r = out["arms"][arm][prot].get(dname)
            if not r: continue
            if r["status"] == "incomplete":
                print("%-9s %-2s %-10s %d/%-7d %-9s %-9s %s" % (arm, prot, dname, r["n_complete"], r["n_requested"], "-", "-", r["status"]))
            else:
                print("%-9s %-2s %-10s %d/%-7d %-9.4f %-9.4f %s"
                      % (arm, prot, dname, r["n_complete"], r["n_requested"],
                         r["window_median"], r["residue_median"], r["status"]))
