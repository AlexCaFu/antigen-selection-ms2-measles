"""The pooled arm under both ESM-2 estimators (M7, the case that fired).

ESM-2 reached a surviving adjusted value against the pooled label set, not against the
single families, so that is where a change of estimator could overturn a conclusion.
This rebuilds the pooled construction under the human host rule, substitutes the masked
marginal for the deposited unmasked score in the language model configurations, and
reports the class medians and Holm adjusted values side by side.

The percentile rank configurations are untouched and serve as the control: their values
must be identical between the two runs, since only the language model scores change.
"""
import contextlib
import importlib.util
import io
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
MM = os.path.join(ROOT, "esm_arm", "esm_masked_marginal.json")
OUT = os.path.join(ROOT, "results", "estimator_pooled_arm.json")
W = 15
PERM = int(os.environ.get("PERM_POOLED", "5000000"))
SEED = 42
TAG = {"t6_8M": "ESM-2 t6 w15 mean", "t12_35M": "ESM-2 t12 w15 mean",
       "t30_150M": "ESM-2 t30 w15 mean", "t33_650M": "ESM-2 t33 w15 mean"}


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
# central_claim_controls.py imports label_construction_decomposition.py itself and leaves
# that module's output file open, so loading it a second time here deadlocks on the write.
# Reuse the module object it already created rather than importing it again.
dec = ccc.mod
CFG, holm, strat_test_many = ccc.CFG, ccc.holm, ccc.strat_test_many


def human_host(r):
    return str(r.get("host_organism_name", "")).startswith("Homo sapiens")


def pooled_labels():
    """Construction C under the human host rule, as pooled_host_control.py builds it."""
    return dec.call(dec.per_assay([
        (dec.M, lambda r: human_host(r) and "presentation" not in str(r.get("assay_names", ""))),
        (dec.T, human_host), (dec.B, human_host)]))


def windows(per_residue, L):
    return {st: -sum(per_residue[st - 1:st - 1 + W]) / float(W)
            for st in range(1, L - W + 2)}


def main():
    with io.open(MM, encoding="utf8") as fh:
        mmj = json.load(fh)["entries"]
    masked_F = {TAG[k.split("|")[0]]: windows(v["masked"], v["L"])
                for k, v in mmj.items() if k.endswith("|F")}
    missing = [t for t in TAG.values() if t not in masked_F and t in CFG]
    if missing:
        raise SystemExit("masked scores missing for: %s" % missing)

    lab = pooled_labels()
    P = {int(w) for w, v in lab.items() if v == "pos"}
    N = {int(w) for w, v in lab.items() if v == "neg"}

    arms = {}
    for arm in ("unmasked", "masked"):
        cfg = dict(CFG)
        if arm == "masked":
            for t, sc in masked_F.items():
                if t in cfg:
                    cfg[t] = sc
        res, ev = strat_test_many(cfg, P, N, perm=PERM, seed=SEED)
        names = sorted(res)
        ps = [res[n]["p"] for n in names]
        adj = holm(ps)
        arms[arm] = {
            "evaluable_classes": ev,
            "rows": {n: {"class_median": round(res[n]["t"], 4),
                         "p": round(res[n]["p"], 6),
                         "p_holm": round(a, 4)}
                     for n, a in zip(names, adj)},
            "survivors_at_0_05": sum(1 for a in adj if a < 0.05),
            "smallest_holm": round(min(adj), 4),
        }

    out = {"note": "the pooled per-assay construction under the human host rule, with the "
                   "language model configurations scored by the deposited unmasked estimator "
                   "and by the masked marginal; the percentile rank configurations are "
                   "identical in both arms and serve as the control",
           "protein": "F", "permutations": PERM, "seed": SEED,
           "pos_windows": len(P), "neg_windows": len(N), "arms": arms}

    # control: the configurations that did not change must not have moved
    moved = [n for n in arms["unmasked"]["rows"]
             if n not in masked_F
             and arms["unmasked"]["rows"][n]["class_median"] != arms["masked"]["rows"][n]["class_median"]]
    out["control_unchanged_configurations_that_moved"] = moved

    with io.open(OUT, "w", encoding="utf8") as fh:
        json.dump(out, fh, indent=1, sort_keys=True)
    print("wrote", os.path.relpath(OUT, ROOT))
    print("pooled arm, fusion protein: %d positive / %d negative windows, classes %s"
          % (len(P), len(N), arms["unmasked"]["evaluable_classes"]))
    print("control, unchanged configurations that moved:", moved or "none")
    print("\n  %-34s %-21s %-21s" % ("configuration", "unmasked", "masked"))
    for n in sorted(arms["unmasked"]["rows"]):
        u = arms["unmasked"]["rows"][n]; m = arms["masked"]["rows"][n]
        star = " *" if n in masked_F else ""
        print("  %-34s %.4f  Holm %.4f   %.4f  Holm %.4f%s"
              % (n, u["class_median"], u["p_holm"], m["class_median"], m["p_holm"], star))
    print("\nsurvivors at 0.05: unmasked %d, masked %d; smallest Holm %.4f -> %.4f"
          % (arms["unmasked"]["survivors_at_0_05"], arms["masked"]["survivors_at_0_05"],
             arms["unmasked"]["smallest_holm"], arms["masked"]["smallest_holm"]))


if __name__ == "__main__":
    main()
