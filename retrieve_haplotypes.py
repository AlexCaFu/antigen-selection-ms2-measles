# Retrieval for the corrected input sampling axis, drawn from distinct
# haplotypes. Same determinant-keyed cache and same harness as every other
# retrieval in this deposit, so a response already held is served from cache.
import json, os, sys, time
BASE = os.path.dirname(os.path.abspath(__file__))
CLS = sys.argv[1] if len(sys.argv) > 1 else "II"
budget = float(sys.argv[2]) if len(sys.argv) > 2 else 600.0
if CLS == "II":
    import retrieve_mhcii as R
    METHOD, LENGTH, PANEL = "netmhciipan_el-4.3", "15", "refset_classII.txt"
else:
    import retrieve_mhci as R
    METHOD, LENGTH, PANEL = "netmhcpan_el-4.1", "9", "refset_classI.txt"

hap = json.load(open(os.path.join(BASE, "haplotype_sequences.json")))
alleles = sorted({l.split(",")[0].strip() for l in open(os.path.join(BASE, PANEL)) if l.strip()})
jobs = []
for prot in ("H", "F"):
    for rec in hap["proteins"][prot]["sequences"]:
        for a in alleles:
            jobs.append((rec["sha256"], rec["seq"], a))
nw = int(os.environ.get("NWORKERS", "1")); wi = int(os.environ.get("WORKER", "0"))
jobs = [j for k, j in enumerate(jobs) if k % nw == wi]
t0 = time.time(); new = hit = fail = 0
delay = float(os.environ.get("DELAY", "0"))
for sha, seq, allele in jobs:
    if time.time() - t0 > budget: break
    if delay: time.sleep(delay)
    rec = None
    for attempt in range(4):
        try:
            rec, cached = R.fetch(METHOD, allele, LENGTH, seq, sha); break
        except Exception as e:
            time.sleep(3 * (attempt + 1))
    if rec is None: fail += 1; continue
    hit += int(cached); new += int(not cached)
print("class %s w%s: cached=%d new=%d fail=%d assigned=%d elapsed=%.0fs"
      % (CLS, wi, hit, new, fail, len(jobs), time.time() - t0))
