# Input sampling axis: class I predictions for a reproducible draw of real sequences,
# retrieved through the same determinant-keyed cache as the consensus arm.
import json, os, sys, time
import retrieve_mhci as R

BASE = os.path.dirname(os.path.abspath(__file__))
METHOD, LENGTH = "netmhcpan_el-4.1", "9"

if __name__ == "__main__":
    budget = float(sys.argv[1]) if len(sys.argv) > 1 else 120.0
    samp = json.load(open(os.path.join(BASE, "sampled_sequences.json")))
    alleles = sorted({l.split(",")[0].strip() for l in open(os.path.join(BASE, "refset_classI.txt")) if l.strip()})
    jobs = []
    for prot in ("H", "F"):
        seen = set()
        for rec in samp[prot]["sequences"]:
            if rec["sha256"] in seen: continue
            seen.add(rec["sha256"])
            for a in alleles: jobs.append((prot, rec["sha256"], rec["seq"], a))
    nw = int(os.environ.get("NWORKERS", "1")); wi = int(os.environ.get("WORKER", "0"))
    jobs = [j for k, j in enumerate(jobs) if k % nw == wi]
    start = time.time(); new = 0; cached = 0; failed = 0
    for prot, sha, seq, allele in jobs:
        if time.time() - start > budget: break
        rec = None
        for attempt in range(4):
            try:
                rec, hit = R.fetch(METHOD, allele, LENGTH, seq, sha); break
            except Exception as e:
                last = f"{type(e).__name__} {e}".replace("\n", " ")
                time.sleep(3 * (attempt + 1))
        if rec is None:
            failed += 1; print(f"FAIL {prot} {sha[:8]} {allele}: {last}"); continue
        cached += int(hit); new += int(not hit)
        if not hit: time.sleep(1.2)
    print(f"worker {wi}: cached={cached} new={new} failed={failed} of {len(jobs)} assigned")
