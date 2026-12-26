# Retrieve all curated IEDB epitope records for measles, with resumable
# determinant-keyed caching, matching the convention used by the prediction
# harnesses in this deposit.
import hashlib, json, os, subprocess, sys, time

BASE = "https://query-api.iedb.org/epitope_search"
FILT = "parent_source_antigen_source_org_name=like.*easles*&order=structure_id.asc"
PAGE = 100
CACHE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "cache")

def determinant(offset, limit):
    s = "|".join([BASE, FILT, str(offset), str(limit)])
    return hashlib.sha256(s.encode()).hexdigest()

def fetch(offset, limit):
    key = determinant(offset, limit)
    path = os.path.join(CACHE, key + ".json")
    if os.path.exists(path):
        with open(path) as fh:
            return json.load(fh), True
    url = "%s?%s&limit=%d&offset=%d" % (BASE, FILT.replace("*", "%2A"), limit, offset)
    out = subprocess.run(["curl", "-sS", "--fail-with-body", "--max-time", "120",
                          "-H", "Accept: application/json", url],
                         capture_output=True)
    if out.returncode != 0:
        raise RuntimeError("curl %d at offset %d: %s" % (out.returncode, offset, out.stderr.decode()[:200]))
    body = out.stdout.decode("utf8")
    recs = json.loads(body)
    if not isinstance(recs, list):
        raise RuntimeError("non-list body at offset %d: %s" % (offset, body[:200]))
    tmp = path + ".tmp"
    with open(tmp, "w") as fh:
        json.dump(recs, fh)
    os.replace(tmp, path)
    return recs, False

total = int(sys.argv[1])
all_recs, cached = [], 0
for off in range(0, total, PAGE):
    recs, was_cached = fetch(off, PAGE)
    cached += 1 if was_cached else 0
    all_recs.extend(recs)
    if not was_cached:
        time.sleep(0.5)
    sys.stderr.write("offset %d: %d records%s\n" % (off, len(recs), " (cached)" if was_cached else ""))
ids = [r["structure_id"] for r in all_recs]
print(json.dumps({"retrieved": len(all_recs), "distinct_structure_ids": len(set(ids)),
                  "pages": (total + PAGE - 1)//PAGE, "pages_from_cache": cached}))
with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "measles_epitopes_raw.json"), "w") as fh:
    json.dump(all_recs, fh)
