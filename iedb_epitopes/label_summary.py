# Derive and deposit the scalar summaries of the external label set that the
# manuscript states: permissive base rates, unambiguous counts, and the fraction
# of each protein's window set that carries a label. These were previously
# quoted from a console run and were traceable only by re-deriving them.
import io, json, os
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
L = json.load(io.open(os.path.join(HERE, "classII_external_labels.json"), encoding="utf8"))
cons = json.load(io.open(os.path.join(ROOT, "measles_consensus.json"), encoding="utf8"))
WIDTH = 15
out = {"generated": "2026-12-26", "window_width": WIDTH, "proteins": {}}
for prot, lab in L.items():
    seq = cons[prot]["consensus"] if isinstance(cons[prot], dict) else cons[prot]
    n_windows = len(seq) - WIDTH + 1
    n_lab = len(lab)
    any_pos = sum(1 for v in lab.values() if v["any_pos"])
    pos = sum(1 for v in lab.values() if v["unambiguous"] == "pos")
    neg = sum(1 for v in lab.values() if v["unambiguous"] == "neg")
    mix = sum(1 for v in lab.values() if v["unambiguous"] == "mixed")
    out["proteins"][prot] = {
        "n_windows": n_windows, "n_labelled": n_lab,
        "labelled_fraction": n_lab / n_windows,
        "permissive_positive": any_pos,
        "permissive_base_rate": any_pos / n_lab,
        "unambiguous_positive": pos, "unambiguous_negative": neg, "mixed_excluded": mix,
        "unambiguous_base_rate": pos / (pos + neg)}
    r = out["proteins"][prot]
    print("%s: %d of %d windows labelled (%.4f)  permissive base rate %.4f  unambiguous %d pos %d neg (%.4f)  mixed %d"
          % (prot, n_lab, n_windows, r["labelled_fraction"], r["permissive_base_rate"], pos, neg,
             r["unambiguous_base_rate"], mix))
json.dump(out, io.open(os.path.join(ROOT, "results", "label_summary.json"), "w", encoding="utf8"), indent=1)
print("written results/label_summary.json")
