# ESM-2 scoring of the drawn haplotypes, for the model size axis with an interval.
#
# The interval on this axis comes from resampling input sequences, not
# checkpoints: four published checkpoints are a chosen set, not a draw from a
# population, so resampling them would quantify nothing. Scoring every drawn
# haplotype with every checkpoint gives the model size agreement computed
# separately on ten sequences per protein, and the spread across sequences is an
# interval with a referent.
#
# Determinism settings are identical to the deposited consensus run: single
# thread, eager attention, float32, batch of one, revisions pinned by commit.
# Each checkpoint is loaded once and used for all twenty sequences, rather than
# reloaded per sequence.
import os, sys, json, hashlib, time
for v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[v] = "1"
import torch
from transformers import AutoTokenizer, AutoModelForMaskedLM
torch.set_num_threads(1); torch.set_num_interop_threads(1)

REV = {"esm2_t6_8M_UR50D": "c731040fcd8d73dceaa04b0a8e6329b345b0f5df",
       "esm2_t12_35M_UR50D": "6fbf070e65b0b7291e7bbcd451118c216cff79d8",
       "esm2_t30_150M_UR50D": "a695f6045e2e32885fa60af20c13cb35398ce30c",
       "esm2_t33_650M_UR50D": "08e4846e537177426273712802403f7ba8261b6c"}
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
hap = json.load(open(os.path.join(ROOT, "haplotype_sequences.json")))

targets = []
for prot in ("H", "F"):
    for e in hap["proteins"][prot]["sequences"]:
        targets.append((prot, e["accession"], e["sha256"], e["seq"]))
print("sequences to score: %d" % len(targets), flush=True)

out = {}
for repo, rev in REV.items():
    t0 = time.time()
    rid = "facebook/" + repo
    tok = AutoTokenizer.from_pretrained(rid, revision=rev)
    mod = AutoModelForMaskedLM.from_pretrained(rid, revision=rev, dtype=torch.float32,
                                               attn_implementation="eager", use_safetensors=True)
    mod.eval()
    npar = sum(p.numel() for p in mod.parameters())
    load = time.time() - t0
    for prot, acc, sha, seq in targets:
        assert hashlib.sha256(seq.encode()).hexdigest() == sha, "sequence digest mismatch for %s" % acc
        enc = tok(seq, return_tensors="pt", add_special_tokens=True)
        with torch.inference_mode():
            logits = mod(**enc).logits[0]
        lp = torch.log_softmax(logits, dim=-1)
        ids = enc["input_ids"][0]
        # wild-type marginal: log probability of the observed residue at each
        # position, excluding the special tokens at either end
        vals = [float(lp[i, ids[i]]) for i in range(1, len(ids) - 1)]
        assert len(vals) == len(seq), "length mismatch %d against %d" % (len(vals), len(seq))
        out["%s|%s|%s" % (repo, prot, sha)] = {"accession": acc, "protein": prot,
                                               "sequence_sha256": sha, "L": len(seq),
                                               "per_residue": vals}
    print("%-22s params=%d load=%.1fs total=%.1fs" % (repo, npar, load, time.time() - t0), flush=True)
json.dump({"generated": "2026-12-26", "revisions": REV,
           "note": "wild-type marginal per residue, one entry per checkpoint and sequence",
           "scores": out},
          open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "esm_haplotype_scores.json"), "w"))
print("written, %d score vectors" % len(out))
