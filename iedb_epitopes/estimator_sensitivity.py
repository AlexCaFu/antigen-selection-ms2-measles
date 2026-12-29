"""Does the ESM-2 result survive a change of estimator (M7)?

The deposited ESM-2 scores read the probability of the observed residue with that
position visible to the model, which raises it. A reviewer held that without the masked
marginal the negative ESM-2 result is not interpretable. This recomputes, for every
checkpoint whose masked scores are deposited, the window scores under both estimators,
the agreement of the selected window sets, and the class medians against the external
labels, so the question is settled by the statistic and not by the per-residue bias.

The masked values are in esm_arm/esm_masked_marginal.json, computed on the same
consensus sequences as esm_arm/esm_scores.json and keyed by their checksums.
"""
import contextlib
import importlib.util
import io
import json
import os
import statistics

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
MM = os.path.join(ROOT, "esm_arm", "esm_masked_marginal.json")
DEP = os.path.join(ROOT, "esm_arm", "esm_scores.json")
LAB = os.path.join(ROOT, "results", "external_labels_stratified.json")
OUT = os.path.join(ROOT, "results", "estimator_sensitivity.json")
W = 15
K = 20
SEED = 42

NAME = {"t6_8M": "esm2_t6_8M_UR50D", "t12_35M": "esm2_t12_35M_UR50D",
        "t30_150M": "esm2_t30_150M_UR50D", "t33_650M": "esm2_t33_650M_UR50D"}


def load(name, path, **env):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    saved = {k: os.environ.get(k) for k in env}
    os.environ.update({k: str(v) for k, v in env.items()})
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            try:
                spec.loader.exec_module(m)
            except SystemExit:
                pass
    finally:
        for k, v in saved.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v
    return m


ccc = load("ccc", os.path.join(HERE, "central_claim_controls.py"), PERM=1, CCC_IMPORT_ONLY=1)
strat_test_many = ccc.strat_test_many


def windows(per_residue, L):
    """Window score as the deposit forms it: negated mean over the 15 residues."""
    return {st: -sum(per_residue[st - 1:st - 1 + W]) / float(W)
            for st in range(1, L - W + 2)}


def jaccard(a, b):
    a, b = set(a), set(b)
    return len(a & b) / len(a | b) if (a | b) else None


def main():
    with io.open(MM, encoding="utf8") as fh:
        mmj = json.load(fh)
    with io.open(DEP, encoding="utf8") as fh:
        dep = json.load(fh)
    with io.open(LAB, encoding="utf8") as fh:
        sets = json.load(fh)["sets"]

    res = {"note": "window scores, selection agreement and class medians under the deposited "
                   "unmasked estimator and under the masked marginal, on the consensus",
           "window_width": W, "top_k": K, "checkpoints": {}}

    for ck, ent in sorted(mmj["entries"].items()):
        tag, prot = ck.split("|")
        L = ent["L"]
        dk = "%s|%s" % (NAME[tag], prot)
        if dk not in dep:
            res["checkpoints"][ck] = {"skipped": "no deposited unmasked score under %s" % dk}
            continue
        # the deposited unmasked per-residue vector, and this run's own copy of it
        dep_un = dep[dk]["per_residue_full33"]
        own_un = ent["unmasked"]
        agree = max(abs(a - b) for a, b in zip(dep_un, own_un))
        w_un = windows(dep_un, L)
        w_mm = windows(ent["masked"], L)
        top_un = sorted(w_un, key=lambda s: w_un[s])[:K]
        top_mm = sorted(w_mm, key=lambda s: w_mm[s])[:K]
        entry = {
            "L": L,
            "max_abs_difference_against_deposited_unmasked": round(agree, 6),
            "top%d_jaccard_unmasked_vs_masked" % K: round(jaccard(top_un, top_mm), 4),
            "top%d_shared" % K: len(set(top_un) & set(top_mm)),
            "by_family": {},
        }
        for fam, S in sorted(sets.items()):
            lab = S["labels"].get(prot, {})
            P = sorted(int(s) for s, v in lab.items() if v["unambiguous"] == "pos")
            N = sorted(int(s) for s, v in lab.items() if v["unambiguous"] == "neg")
            if len(P) < 5 or len(N) < 5:
                continue
            got = {}
            for label, sc in (("unmasked", w_un), ("masked", w_mm)):
                r, ev = strat_test_many({"x": sc}, P, N, perm=20000, seed=SEED)
                if r:
                    got[label] = {"class_median": round(r["x"]["t"], 4),
                                  "p": round(r["x"]["p"], 5) if "p" in r["x"] else None,
                                  "evaluable_classes": ev}
            if len(got) == 2:
                got["shift"] = round(got["masked"]["class_median"]
                                     - got["unmasked"]["class_median"], 4)
                entry["by_family"][fam] = got
        res["checkpoints"][ck] = entry

    with io.open(OUT, "w", encoding="utf8") as fh:
        json.dump(res, fh, indent=1, sort_keys=True)
    print("wrote", os.path.relpath(OUT, ROOT))
    for ck, e in sorted(res["checkpoints"].items()):
        if "skipped" in e:
            print("  %-14s %s" % (ck, e["skipped"])); continue
        print("\n  %-14s own unmasked vs deposited: max |diff| %.2e | top-20 Jaccard %.4f (%d shared)"
              % (ck, e["max_abs_difference_against_deposited_unmasked"],
                 e["top%d_jaccard_unmasked_vs_masked" % K], e["top%d_shared" % K]))
        for fam, g in e["by_family"].items():
            print("     %-22s class median %.4f -> %.4f  (shift %+.4f)"
                  % (fam, g["unmasked"]["class_median"], g["masked"]["class_median"], g["shift"]))


if __name__ == "__main__":
    main()
