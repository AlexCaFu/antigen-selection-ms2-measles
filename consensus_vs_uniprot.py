#!/usr/bin/env python3
"""How far the scored consensus sequences sit from their UniProt reference entries.

Supports the pretraining-exposure statement in manuscript section 2.7. The point
at issue is whether the sequences actually scored by ESM-2 are themselves UniProt
records, which they are not, or sequences close enough to cluster with them, which
they are.

The two UniProt sequences are embedded below as retrieved from rest.uniprot.org on
30 December 2026, on the same footing as the cached service responses: they cannot
be regenerated identically if UniProt revises an entry, and embedding them lets this
script run with no network. The comparison itself is recomputed here from
measles_consensus.json every time.

UniProt data are licensed CC BY 4.0.
"""
import json, io, os, hashlib

HERE = os.path.dirname(os.path.abspath(__file__))
R = lambda *p: os.path.join(HERE, *p)

RETRIEVED_UTC = "2026-12-30"
ACC = {"H": "P08362", "F": "P69353"}
UNIPROT = {
"H": ("MSPQRDRINAFYKDNPHPKGSRIVINREHLMIDRPYVLLAVLFVMFLSLIGLLAIAGIRLHRAAIYTAEIHKSLSTNLDVTNSIEHQVKDVLTPLFKIIGDEVGLRTPQRFTDLVKFISD"
      "KIKFLNPDREYDFRDLTWCINPPERIKLDYDQYCADVAAEELMNALVNSTLLETRTTNQFLAVSKGNCSGPTTIRGQFSNMSLSLLDLYLGRGYNVSSIVTMTSQGMYGGTYLVEKPNLS"
      "SKRSELSQLSMYRVFEVGVIRNPGLGAPVFHMTNYLEQPVSNDLSNCMVALGELKLAALCHGEDSITIPYQGSGKGVSFQLVKLGVWKSPTDMQSWVPLSTDDPVIDRLYLSSHRGVIAD"
      "NQAKWAVPTTRTDDKLRMETCFQQACKGKIQALCENPEWAPLKDNRIPSYGVLSVDLSLTVELKIKIASGFGPLITHGSGMDLYKSNHNNVYWLTIPPMKNLALGVINTLEWIPRFKVSP"
      "YLFNVPIKEAGEDCHAPTYLPAEVDGDVKLSSNLVILPGQDLQYVLATYDTSRVEHAVVYYVYSPSRSFSYFYPFRLPIKGVPIELQVECFTWDQKLWCRHFCVLADSESGGHITHSGME"
      "GMGVSCTVTREDGTNRR"),
"F": ("MGLKVNVSAIFMAVLLTLQTPTGQIHWGNLSKIGVVGIGSASYKVMTRSSHQSLVIKLMPNITLLNNCTRVEIAEYRRLLRTVLEPIRDALNAMTQNIRPVQSVASSRRHKRFAGVVLAG"
      "AALGVATAAQITAGIALHQSMLNSQAIDNLRASLETTNQAIEAIRQAGQEMILAVQGVQDYINNELIPSMNQLSCDLIGQKLGLKLLRYYTEILSLFGPSLRDPISAEISIQALSYALGG"
      "DINKVLEKLGYSGGDLLGILESRGIKARITHVDTESYFIVLSIAYPTLSEIKGVIVHRLEGVSYNIGSQEWYTTVPKYVATQGYLISNFDESSCTFMPEGTVCSQNALYPMSPLLQECLR"
      "GSTKSCARTLVSGSFGNRFILSQGNLIANCASILCKCYTTGTIINQDPDKILTYIAADHCPVVEVNGVTIQVGSRRYPDAVYLHRIDLGPPISLERLDVGTNLGNAIAKLEDAKELLESS"
      "DQILRSMKGLSSTSIVYILIAVCLGGLIGIPALICCCRGRCNKKGEQVGMSRPGLKPDLTGTSKSYVRSL"),
}
W = 15

d = json.load(io.open(R("measles_consensus.json"), encoding="utf8"))
cons = {k: (v["consensus"] if isinstance(v, dict) else v) for k, v in d.items()
        if isinstance(v, (dict, str))}

out = {"purpose": "identity between the scored consensus sequences and their UniProt reference entries",
       "uniprot_retrieved_utc": RETRIEVED_UTC, "window_width": W,
       "note": "the scored sequences are project consensus sequences, not UniProt records; "
               "this file measures how far apart they are",
       "proteins": {}}
for p in ("H", "F"):
    a, b = UNIPROT[p], cons[p]
    if len(a) != len(b):
        raise AssertionError("%s: UniProt length %d against consensus length %d" % (p, len(a), len(b)))
    diffs = [(i + 1, x, y) for i, (x, y) in enumerate(zip(a, b)) if x != y]
    dpos = {i for i, _, _ in diffs}
    nwin = len(a) - W + 1
    affected = sum(1 for s in range(1, nwin + 1) if any(s <= i <= s + W - 1 for i in dpos))
    out["proteins"][p] = {
        "accession": ACC[p], "length": len(a),
        "differing_positions": len(diffs),
        "percent_identity": round((len(a) - len(diffs)) / len(a) * 100, 2),
        "substitutions": ["%d%s>%s" % t for t in diffs],
        "windows_total": nwin,
        "windows_containing_a_difference": affected,
        "windows_identical_to_the_uniprot_entry": nwin - affected,
        "percent_windows_identical": round((nwin - affected) / nwin * 100, 2),
        "consensus_sha256": hashlib.sha256(b.encode()).hexdigest(),
        "uniprot_sha256": hashlib.sha256(a.encode()).hexdigest(),
    }
    q = out["proteins"][p]
    print("%s against %s: %d differing positions, %.2f percent identity; %d of %d windows identical (%.2f percent)"
          % (p, ACC[p], q["differing_positions"], q["percent_identity"],
             q["windows_identical_to_the_uniprot_entry"], q["windows_total"], q["percent_windows_identical"]))

path = R("results", "consensus_vs_uniprot.json")
io.open(path, "w", encoding="utf8").write(json.dumps(out, indent=2, sort_keys=True))
print("written results/consensus_vs_uniprot.json")
