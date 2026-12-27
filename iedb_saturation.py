# Saturation of the curated IEDB linear epitope record over the project's own
# haemagglutinin and fusion protein consensus.
#
# This is a measurement of the validation substrate, made for the 2026 project's
# final report against protocol objective 5. It is not a manuscript two result.
# An earlier measurement of the same quantity was made on a fourteen antigen
# subset against UniProt reference records that differ from this project's
# register, in particular AAF85673.1 for measles haemagglutinin, so its figures
# were not quotable. This recomputation uses the project consensus and the
# project's own retrieved record.
#
# A window counts as covered when it lies entirely inside at least one curated
# linear epitope that maps to the same protein by exact substring identity.
# Coverage is reported for the nine-mer and fifteen-mer windows that the class I
# and class II arms respectively use, over all curated linear epitopes and over
# the subset carrying a B cell assay identifier.
import json, io, os, hashlib

HERE = os.path.dirname(os.path.abspath(__file__))
R = lambda *p: os.path.join(HERE, *p)
RAW = json.load(io.open(R("iedb_epitopes", "measles_epitopes_raw.json"), encoding="utf8"))
seq = {k: (v["consensus"] if isinstance(v, dict) else v)
       for k, v in json.load(io.open(R("measles_consensus.json"), encoding="utf8")).items()}
import re
HRE = re.compile(r"h[ae]+magglutinin", re.I); FRE = re.compile(r"fusion", re.I)

def proteins(r):
    o = set()
    for a in (r.get("curated_source_antigens") or []):
        n = a.get("name", "")
        if HRE.search(n): o.add("H")
        if FRE.search(n): o.add("F")
    return o

def covered_positions(prot, bcell_only):
    s = seq[prot]; cov = [False] * len(s); n_ep = 0
    for r in RAW:
        if r.get("structure_type") != "Linear peptide": continue
        e = r.get("linear_sequence")
        if not e: continue
        if prot not in proteins(r): continue
        if bcell_only and not (r.get("bcell_ids") or []): continue
        hit = False
        start = s.find(e)
        while start != -1:
            for i in range(start, start + len(e)): cov[i] = True
            hit = True
            start = s.find(e, start + 1)
        n_ep += 1 if hit else 0
    return cov, n_ep

out = {"generated": "2026-12-27",
       "note": "saturation of the curated IEDB linear epitope record over the project "
               "consensus; a validation substrate measurement for the final report, "
               "not a manuscript two result",
       "consensus_lengths": {k: len(v) for k, v in seq.items()},
       "proteins": {}}
for prot in ("H", "F"):
    d = {}
    for label, bonly in (("all_curated_linear_epitopes", False), ("b_cell_assay_subset", True)):
        cov, n_ep = covered_positions(prot, bonly)
        e = {"epitopes_mapped": n_ep,
             "residues_covered": sum(cov),
             "residue_fraction": round(sum(cov) / float(len(cov)), 4)}
        for k in (9, 15):
            tot = len(cov) - k + 1
            full = sum(1 for i in range(tot) if all(cov[i:i+k]))
            e["window_%d_total" % k] = tot
            e["window_%d_covered" % k] = full
            e["window_%d_saturation" % k] = round(full / float(tot), 4)
        d[label] = e
    out["proteins"][prot] = d

path = R("results", "iedb_saturation.json")
io.open(path, "w", encoding="utf8").write(json.dumps(out, indent=1, sort_keys=True))
for prot in ("H", "F"):
    for label, e in out["proteins"][prot].items():
        print("%s %-28s epitopes %3d  residues %.4f  9mer %.4f  15mer %.4f"
              % (prot, label, e["epitopes_mapped"], e["residue_fraction"],
                 e["window_9_saturation"], e["window_15_saturation"]))
print("written:", os.path.relpath(path, HERE),
      hashlib.sha256(io.open(path, "rb").read()).hexdigest()[:16])
