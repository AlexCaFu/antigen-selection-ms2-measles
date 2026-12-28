"""Overlap between the three family label sets, which the decomposition did not measure.

Section 2.8 states that families are kept separate because pooling them destroys
unambiguity rather than adding labels: a window unanimous within one family can be
mixed across families. That claim is about which windows the families share and
whether they agree on them, and neither was computed. This fills the gap.

Reads the deposited label sets, so it adds no retrieval and no new filtering.
Unit: the labeled window, keyed by its one-based start on the project consensus.
"""
import itertools
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
SRC = os.path.join(ROOT, "results", "external_labels_stratified.json")
OUT = os.path.join(ROOT, "results", "interfamily_overlap.json")

FAMILIES = ("mhc_classII_binding", "tcell_classII", "bcell_linear")


def labeled(sets, family, protein):
    """Windows carrying an unambiguous label, mixed windows excluded as in the builder."""
    d = sets[family]["labels"].get(protein, {})
    return {k: v["unambiguous"] for k, v in d.items() if v["unambiguous"] in ("pos", "neg")}


def jaccard(a, b):
    u = len(a | b)
    return (len(a & b) / u) if u else None


def main():
    with open(SRC) as fh:
        sets = json.load(fh)["sets"]

    res = {
        "note": "pairwise overlap of the three family label sets and their agreement on "
                "shared windows, at the labeled window unit, computed from the deposited "
                "label sets with no further filtering",
        "source": "results/external_labels_stratified.json",
        "unit": "labeled window, one-based start on the project consensus",
        "proteins": {},
    }

    for protein in ("F", "H"):
        lab = {f: labeled(sets, f, protein) for f in FAMILIES}
        sizes = {f: len(lab[f]) for f in FAMILIES}
        pairs = {}
        for a, b in itertools.combinations(FAMILIES, 2):
            ka, kb = set(lab[a]), set(lab[b])
            shared = sorted(ka & kb, key=int)
            disagree = [w for w in shared if lab[a][w] != lab[b][w]]
            pairs["%s vs %s" % (a, b)] = {
                "jaccard": jaccard(ka, kb),
                "shared_windows": len(shared),
                "union_windows": len(ka | kb),
                "windows_labeled_differently": len(disagree),
                "windows_labeled_differently_list": disagree,
            }
        common = set.intersection(*[set(lab[f]) for f in FAMILIES]) if all(lab.values()) else set()
        # a window unanimous in each family separately but not across them
        cross_mixed = [
            w for w in sorted(common, key=int)
            if len({lab[f][w] for f in FAMILIES}) > 1
        ]
        res["proteins"][protein] = {
            "labeled_windows_by_family": sizes,
            "pairwise": pairs,
            "windows_in_all_three": len(common),
            "windows_unanimous_within_each_family_but_mixed_across": len(cross_mixed),
            "those_windows": cross_mixed,
        }

    with open(OUT, "w") as fh:
        json.dump(res, fh, indent=1, sort_keys=True)
    print("wrote", os.path.relpath(OUT, ROOT))
    for protein, v in res["proteins"].items():
        print(" ", protein, v["labeled_windows_by_family"],
              "all three:", v["windows_in_all_three"],
              "cross-mixed:", v["windows_unanimous_within_each_family_but_mixed_across"])
        for k, p in v["pairwise"].items():
            if p["jaccard"] is not None:
                print("    %-44s J=%.4f shared=%d differ=%d"
                      % (k, p["jaccard"], p["shared_windows"], p["windows_labeled_differently"]))


if __name__ == "__main__":
    main()
