# Input sampling axis, class II: same determinant-keyed cache, same sampled draw.
import json, os, sys, time
import retrieve_mhcii as R2
BASE = os.path.dirname(os.path.abspath(__file__))
METHOD, LENGTH = "netmhciipan_el-4.3", "15"
if __name__ == "__main__":
    budget = float(sys.argv[1]) if len(sys.argv) > 1 else 120.0
    samp = json.load(open(os.path.join(BASE, "sampled_sequences.json")))
    alleles = sorted({l.split(",")[0].strip() for l in open(os.path.join(BASE, "refset_classII.txt")) if l.strip()})
    jobs = []
    for prot in ("H", "F"):
        seen = set()
        for rec in samp[prot]["sequences"]:
            if rec["sha256"] in seen: continue
            seen.add(rec["sha256"])
            for a in alleles: jobs.append((prot, rec["sha256"], rec["seq"], a))
    nw = int(os.environ.get("NWORKERS","1")); wi = int(os.environ.get("WORKER","0"))
    jobs = [j for k, j in enumerate(jobs) if k % nw == wi]
    t0=time.time(); new=0; hit=0; fail=0
    for prot, sha, seq, allele in jobs:
        if time.time()-t0 > budget: break
        rec=None
        for attempt in range(4):
            try: rec, cached = R2.fetch(METHOD, allele, LENGTH, seq, sha); break
            except Exception as e:
                last=f"{type(e).__name__} {e}".replace("\n"," "); time.sleep(3*(attempt+1))
        if rec is None: fail+=1; continue
        hit+=int(cached); new+=int(not cached)
    print(f"w{wi}: cached={hit} new={new} fail={fail} assigned={len(jobs)}")
