"""Does the central contrast survive when both arms share one host rule?

The pooled arm of central_claim_controls.py is construction A of the
decomposition, which is the epitope_search structure-level route. That route has
no per-row host field, so the human-host restriction of section 2.8 cannot be
applied to it, and it is not applied to its per-assay twin, construction C
either. The per-family arm reads host-restricted labels. The headline contrast
therefore moved the host rule as well as the label construction.

The restriction removes no row from the MHC class II binding family, so the
family arm is unchanged by it. Only the pooled side can move. This script
rebuilds the per-assay pooled construction with human_host applied to all three
tables and reruns the same residue-class test, so the two arms differ in label
construction alone. See D57.

Run: python3 iedb_epitopes/pooled_host_control.py
"""
import contextlib, importlib.util, io, json, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
PERM = int(os.environ.get("PERM_POOLED", "5000000"))

def load(name, path, **env):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    saved = {k: os.environ.get(k) for k in env}
    os.environ.update({k: str(v) for k, v in env.items()})
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            try: spec.loader.exec_module(m)
            except SystemExit: pass
    finally:
        for k, v in saved.items():
            if v is None: os.environ.pop(k, None)
            else: os.environ[k] = v
    return m

ccc = load("ccc", os.path.join(HERE, "central_claim_controls.py"), PERM=1, CCC_IMPORT_ONLY=1)
dec = load("dec", os.path.join(HERE, "label_construction_decomposition.py"))
CFG, holm, strat_test_many = ccc.CFG, ccc.holm, ccc.strat_test_many

def human_host(r):
    return str(r.get("host_organism_name", "")).startswith("Homo sapiens")

def build(host):
    """Construction C, optionally restricted to human assay hosts."""
    keep = (lambda r: True) if not host else human_host
    return dec.call(dec.per_assay([
        (dec.M, lambda r: keep(r) and "presentation" not in str(r.get("assay_names", ""))),
        (dec.T, keep), (dec.B, keep)]))

out = {"note": "the per-assay pooled construction with and without the human host "
               "restriction, at the residue class unit, so the pooled and per-family "
               "arms can be compared under one host rule",
       "permutations": PERM, "seed": ccc.SEED, "protein": "F", "arms": {}}
# The seed is not set here: strat_test_many binds it from central_claim_controls
# at import time, so the value actually in force is recorded rather than restated.

for host in (False, True):
    lab = build(host)
    P = {int(w) for w, v in lab.items() if v == "pos"}
    N = {int(w) for w, v in lab.items() if v == "neg"}
    # perm must be passed: the module binds its default from PERM at import time,
    # and this script imports it with the draw count forced to 1. See D49.
    res, ev = strat_test_many(CFG, P, N, perm=PERM)
    names = [n for n in CFG if n in res]
    pv = [res[n]["p"] for n in names]
    adj = holm(pv)
    rows = [{"configuration": n, "class_median": round(res[n]["t"], 4),
             "p_stratified": round(res[n]["p"], 4), "p_holm": round(a, 4)}
            for n, a in zip(names, adj)]
    rows.sort(key=lambda r: -r["class_median"])
    key = "host_restricted" if host else "unrestricted"
    out["arms"][key] = {"pos": len(P), "neg": len(N),
                        "mixed": sum(1 for v in lab.values() if v == "mixed"),
                        "evaluable_classes": ev,
                        "survivors_at_0_05": sum(1 for r in rows if r["p_holm"] < 0.05),
                        "smallest_holm": min(r["p_holm"] for r in rows), "rows": rows}
    print("  %-16s %3d pos / %3d neg, %d evaluable classes -> %d of %d survive Holm, smallest %.4f"
          % (key, len(P), len(N), len(ev), out["arms"][key]["survivors_at_0_05"],
             len(rows), out["arms"][key]["smallest_holm"]))

path = os.path.join(ROOT, "results", "pooled_host_control.json")
open(path, "w").write(json.dumps(out, indent=1, sort_keys=True))
print("\nwritten: results/pooled_host_control.json")
