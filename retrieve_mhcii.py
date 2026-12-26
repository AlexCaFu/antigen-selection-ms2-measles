# Retrieval of version-pinned MHC class II predictions for the measles glycoprotein pair.
# The service returns no version in body or headers, so the pinned request string, the
# request date and the full response are recorded per call. Cache key is the determinant
# of the request, which makes the run resumable and idempotent.
import hashlib, json, os, sys, time, urllib.parse, urllib.request, datetime

BASE = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(BASE, "cache2")
URL = "https://tools-cluster-interface.iedb.org/tools_api/mhcii/"
METHOD = "netmhciipan_el-4.3"
LENGTH = "15"

def determinant(method, allele, length, seq_sha):
    s = "|".join([URL, method, allele, length, seq_sha])
    return hashlib.sha256(s.encode()).hexdigest()

def fetch(method, allele, length, seq, seq_sha):
    key = determinant(method, allele, length, seq_sha)
    path = os.path.join(CACHE, key + ".json")
    if os.path.exists(path):
        return json.load(open(path)), True
    data = urllib.parse.urlencode({
        "method": method, "sequence_text": seq, "allele": allele, "length": length
    }).encode()
    req = urllib.request.Request(URL, data=data, headers={
        "User-Agent": "antigen-selection-reproducibility/2 (research; contact via TecNM IT Tijuana)"
    })
    t0 = time.time()
    with urllib.request.urlopen(req, timeout=180) as r:
        body = r.read().decode("utf8", "replace")
        status = r.status
        hdrs = dict(r.headers)
    if not body.split("\n")[0].startswith("allele\t"):
        raise RuntimeError("service returned HTTP %s with a non-TSV body: %s" % (status, body.split("\n")[0][:80]))
    rec = {
        "determinant_key": key,
        "url": URL,
        "method_string_requested": method,
        "allele_requested": allele,
        "length": length,
        "sequence_sha256": seq_sha,
        "sequence_length": len(seq),
        "request_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "http_status": status,
        "elapsed_s": round(time.time() - t0, 3),
        "response_headers": hdrs,
        "response_body": body,
    }
    json.dump(rec, open(path, "w"))
    return rec, False

if __name__ == "__main__":
    budget = float(sys.argv[1]) if len(sys.argv) > 1 else 120.0
    cons = json.load(open(os.path.join(BASE, "measles_consensus.json")))
    alleles = sorted({l.split(",")[0].strip() for l in open(os.path.join(BASE, "refset_classII.txt")) if l.strip()})
    jobs = [(p, a) for p in ("H", "F") for a in alleles]
    nw = int(os.environ.get("NWORKERS", "1")); wi = int(os.environ.get("WORKER", "0"))
    jobs = [j for k, j in enumerate(jobs) if k % nw == wi]
    start = time.time(); done = 0; hit = 0; new = 0
    for prot, allele in jobs:
        if time.time() - start > budget:
            break
        seq = cons[prot]["consensus"]; sha = cons[prot]["sha256"]
        rec = None
        for attempt in range(4):
            try:
                rec, cached = fetch(METHOD, allele, LENGTH, seq, sha); break
            except Exception as e:
                last = f"{type(e).__name__} {e}".replace("\n", " ")
                time.sleep(3 * (attempt + 1))
        if rec is None:
            print(f"FAIL {prot} {allele}: {last}"); continue
        if not cached:
            time.sleep(1.5)
        done += 1; hit += int(cached); new += int(not cached)
    remaining = len(jobs) - sum(
        1 for p, a in jobs
        if os.path.exists(os.path.join(CACHE, determinant(METHOD, a, LENGTH, cons[p]["sha256"]) + ".json")))
    print(f"touched={done} cached={hit} newly_retrieved={new} jobs_total={len(jobs)} still_missing={remaining}")
