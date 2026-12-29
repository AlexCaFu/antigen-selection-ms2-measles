"""Sensitivity of the label mapping to the vaccine strain (M6).

The project consensus is built from records dominated by genotype D8, and experimental
labels are attached to a window by exact fifteen-mer identity. A peptide of the vaccine
strain that differs from the consensus at even one position therefore carries no label,
and every one of the fifteen windows covering that position is affected. This measures
how much of each protein that accounts for, and how many of the labelled windows
actually used in the external comparison are identical in the vaccine strain.

The vaccine strain sequences are deposited as an input, with their accessions, lengths
and checksums, because they come from outside this analysis.
"""
import io
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
VAC = os.path.join(HERE, "inputs", "vaccine_strain_edmonston.json")
CONS = os.path.join(ROOT, "measles_consensus.json")
LAB = os.path.join(ROOT, "results", "external_labels_stratified.json")
OUT = os.path.join(ROOT, "results", "vaccine_strain_mapping.json")
W = 15


def main():
    with io.open(VAC, encoding="utf8") as fh:
        vac = json.load(fh)
    with io.open(CONS, encoding="utf8") as fh:
        cons = json.load(fh)
    with io.open(LAB, encoding="utf8") as fh:
        sets = json.load(fh)["sets"]

    res = {"note": "fifteen-mer agreement between the project consensus and the vaccine "
                   "strain, overall and on the windows that carry a label",
           "vaccine_strain": {k: {kk: vv for kk, vv in v.items() if kk != "sequence"}
                              for k, v in vac["entries"].items()},
           "vaccine_source": vac["source"], "organism": vac["organism"],
           "proteins": {}}

    for prot in ("H", "F"):
        c = cons[prot]["consensus"]
        v = vac["entries"][prot]["sequence"]
        if len(c) != len(v):
            res["proteins"][prot] = {"skipped": "lengths differ, alignment would be needed",
                                     "consensus_length": len(c), "vaccine_length": len(v)}
            continue
        ident = sum(1 for a, b in zip(c, v) if a == b)
        nwin = len(c) - W + 1
        same = {i + 1 for i in range(nwin) if c[i:i + W] == v[i:i + W]}   # one-based starts
        entry = {
            "consensus_length": len(c),
            "identical_residues": ident,
            "percent_identity": round(100.0 * ident / len(c), 2),
            "windows_total": nwin,
            "windows_identical": len(same),
            "percent_windows_identical": round(100.0 * len(same) / nwin, 2),
            "by_family": {},
        }
        for fam, S in sorted(sets.items()):
            lab = S["labels"].get(prot, {})
            starts = [int(s) for s, x in lab.items() if x["unambiguous"] in ("pos", "neg")]
            if not starts:
                continue
            keep = [s for s in starts if s in same]
            entry["by_family"][fam] = {
                "labeled_windows": len(starts),
                "identical_in_vaccine_strain": len(keep),
                "lost_if_mapped_to_the_vaccine_strain": len(starts) - len(keep),
                "percent_retained": round(100.0 * len(keep) / len(starts), 2),
            }
        res["proteins"][prot] = entry

    with io.open(OUT, "w", encoding="utf8") as fh:
        json.dump(res, fh, indent=1, sort_keys=True)
    print("wrote", os.path.relpath(OUT, ROOT))
    for prot, e in res["proteins"].items():
        if "skipped" in e:
            print("  %s: %s" % (prot, e["skipped"])); continue
        print("\n  %s: identity %.2f%%, windows identical %d of %d (%.2f%%)"
              % (prot, e["percent_identity"], e["windows_identical"],
                 e["windows_total"], e["percent_windows_identical"]))
        for fam, f in e["by_family"].items():
            print("     %-22s labeled %3d, identical %3d, lost %3d (%.1f%% retained)"
                  % (fam, f["labeled_windows"], f["identical_in_vaccine_strain"],
                     f["lost_if_mapped_to_the_vaccine_strain"], f["percent_retained"]))


if __name__ == "__main__":
    main()
