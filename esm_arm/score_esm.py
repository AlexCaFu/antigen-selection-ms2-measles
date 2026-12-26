# Wild-type marginal per-residue scoring with ESM-2, pinned by revision.
# Determinism: single thread, eager attention, float32, batch of one, no padding.
import os, sys, json, hashlib, datetime, time
for v in ("OMP_NUM_THREADS","MKL_NUM_THREADS","OPENBLAS_NUM_THREADS"): os.environ[v]="1"
import torch, transformers
from transformers import AutoTokenizer, AutoModelForMaskedLM
torch.set_num_threads(1); torch.set_num_interop_threads(1)

REV={"esm2_t6_8M_UR50D":"c731040fcd8d73dceaa04b0a8e6329b345b0f5df",
     "esm2_t12_35M_UR50D":"6fbf070e65b0b7291e7bbcd451118c216cff79d8",
     "esm2_t30_150M_UR50D":"a695f6045e2e32885fa60af20c13cb35398ce30c",
     "esm2_t33_650M_UR50D":"08e4846e537177426273712802403f7ba8261b6c"}
STD=set("LAGVSERTIDPKQNFYMHWC")

def seqs():
    out={}; name=None
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    for line in open(os.path.join(root, "measles_consensus.fasta")):
        line=line.strip()
        if line.startswith(">"): name=line[1:].split("_")[1]; out[name]=""
        elif name: out[name]+=line
    return out

def score(repo, seq):
    rev=REV[repo]; rid=f"facebook/{repo}"
    tok=AutoTokenizer.from_pretrained(rid, revision=rev)
    mod=AutoModelForMaskedLM.from_pretrained(rid, revision=rev, dtype=torch.float32,
                                             attn_implementation="eager", use_safetensors=True)
    mod.eval()
    enc=tok(seq, return_tensors="pt", add_special_tokens=True)
    with torch.inference_mode():
        logits=mod(**enc).logits[0]                       # tokens x vocab
    lsm=torch.log_softmax(logits, dim=-1)
    ids=enc["input_ids"][0]
    # residue i (1-based) sits at token index i, after <cls>
    full=[]; std=[]
    std_ids=[tok.convert_tokens_to_ids(a) for a in sorted(STD)]
    for i in range(1, len(seq)+1):
        obs=ids[i].item()
        full.append(lsm[i, obs].item())
        sub=torch.log_softmax(logits[i, std_ids], dim=-1)
        std.append(sub[sorted(STD).index(seq[i-1])].item())
    return full, std, {"torch":torch.__version__,"transformers":transformers.__version__,
                       "revision":rev,"n_params":sum(p.numel() for p in mod.parameters())}

if __name__=="__main__":
    S=seqs(); out={}
    for repo in sys.argv[1:]:
        for prot,s in S.items():
            t0=time.time(); full,std,meta=score(repo,s); el=round(time.time()-t0,1)
            out[f"{repo}|{prot}"]={"per_residue_full33":full,"per_residue_std20":std,
                "sequence_sha256":hashlib.sha256(s.encode()).hexdigest(),"L":len(s),
                "elapsed_s":el,"utc":datetime.datetime.now(datetime.timezone.utc).isoformat(),**meta}
            print(f"{repo:22s} {prot} L={len(s)} params={meta['n_params']:,} {el}s", flush=True)
    p="esm_scores.json"
    old=json.load(open(p)) if os.path.exists(p) else {}
    old.update(out); json.dump(old, open(p,"w"))
    print("saved", p)
