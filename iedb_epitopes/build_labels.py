# Build the external experimental label set for class II windows, from curated
# IEDB measles records, matched to the project consensus by exact sequence.
# Coordinate convention is verified against a cached prediction response rather
# than assumed.
import json, io, os, re, glob, collections, hashlib

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
recs = json.load(io.open(os.path.join(HERE, "measles_epitopes_raw.json"), encoding="utf8"))
cons = json.load(io.open(os.path.join(ROOT, "measles_consensus.json"), encoding="utf8"))
seq = {k: (v["consensus"] if isinstance(v, dict) else v) for k, v in cons.items()}

# Verify the start-index convention from a cached class II response: the peptide
# reported at a given start must equal the consensus substring at that start.
conv = {}
for f in sorted(glob.glob(os.path.join(ROOT, "cache2", "*.json")))[:40]:
    try:
        d = json.load(io.open(f, encoding="utf8"))
    except Exception:
        continue
    body = d.get("response_body") if isinstance(d, dict) else None
    if not body:
        continue
    lines = [l for l in body.split("\n") if l.strip()]
    if not lines or not lines[0].startswith("allele\t"):
        continue
    hdr = lines[0].split("\t")
    try:
        iS, iPep = hdr.index("start"), hdr.index("peptide")
    except ValueError:
        continue
    for l in lines[1:6]:
        p = l.split("\t")
        st, pep = int(p[iS]), p[iPep]
        for prot, s in seq.items():
            if s[st-1:st-1+len(pep)] == pep:
                conv[prot] = conv.get(prot, 0) + 1   # 1-based
            elif s[st:st+len(pep)] == pep:
                conv[prot] = conv.get(prot, 0) - 1   # 0-based
    if len(conv) == len(seq):
        break
print("coordinate convention evidence (positive means 1-based start):", conv)
assert conv and all(v > 0 for v in conv.values()), "start convention not established as 1-based"

HRE, FRE = re.compile(r"h[ae]+magglutinin", re.I), re.compile(r"fusion", re.I)
def proteins(r):
    out = set()
    for a in (r.get("curated_source_antigens") or []):
        n = a.get("name", "")
        if HRE.search(n): out.add("H")
        if FRE.search(n): out.add("F")
    return out

labels = {p: collections.defaultdict(lambda: {"pos": 0, "neg": 0, "ids": [], "pmids": set()}) for p in seq}
multi = collections.Counter()
for r in recs:
    if r.get("structure_type") != "Linear peptide": continue
    if r.get("linear_sequence_length") != 15: continue
    s = r.get("linear_sequence")
    if not s: continue
    q = r.get("qualitative_measures") or []
    npos = sum(1 for x in q if str(x).startswith("Positive"))
    nneg = sum(1 for x in q if str(x) == "Negative")
    for p in proteins(r):
        starts = [i + 1 for i in range(len(seq[p]) - 14) if seq[p][i:i+15] == s]
        if not starts: continue
        if len(starts) > 1: multi[p] += 1
        for st in starts:
            e = labels[p][st]
            e["pos"] += npos; e["neg"] += nneg
            e["ids"].append(r["structure_id"])
            for pm in (r.get("pubmed_ids") or []): e["pmids"].add(pm)

out = {}
for p in seq:
    d = {}
    for st, e in labels[p].items():
        any_pos = e["pos"] > 0
        unambiguous = "pos" if (e["pos"] > 0 and e["neg"] == 0) else ("neg" if (e["neg"] > 0 and e["pos"] == 0) else "mixed")
        d[str(st)] = {"any_pos": any_pos, "unambiguous": unambiguous,
                      "n_pos_assays": e["pos"], "n_neg_assays": e["neg"],
                      "structure_ids": sorted(e["ids"]), "n_pubmed": len(e["pmids"])}
    out[p] = d
    n = len(d)
    ap = sum(1 for v in d.values() if v["any_pos"])
    up = sum(1 for v in d.values() if v["unambiguous"] == "pos")
    un = sum(1 for v in d.values() if v["unambiguous"] == "neg")
    um = sum(1 for v in d.values() if v["unambiguous"] == "mixed")
    print("%s: %d labelled windows of %d  |  any_pos %d (%.4f)  |  unambiguous pos %d neg %d mixed %d  |  sequences matching >1 position: %d"
          % (p, n, len(seq[p]) - 14, ap, ap / n, up, un, um, multi[p]))

path = os.path.join(HERE, "classII_external_labels.json")
with io.open(path, "w", encoding="utf8") as fh:
    json.dump(out, fh, indent=1, sort_keys=True)
print("written:", path, hashlib.sha256(io.open(path, "rb").read()).hexdigest()[:16])
