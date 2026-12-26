# Retrieve per-assay records for measles from the IEDB query API.
#
# epitope_search returns deduplicated sets of distinct values per structure, so an
# outcome there cannot be attributed to an assay family or to an MHC class (see
# D20). The three assay tables return one row per assay and are the only source
# that supports the stratification D19 requires.
#
# The API refuses offset without an explicit order, to guarantee consistent
# paging. Two unordered calls returned different first records, so paging without
# an order clause would silently duplicate and drop records.
import json, io, os, hashlib, subprocess, time

HERE = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(HERE, "assay_cache")
os.makedirs(CACHE, exist_ok=True)
ORG = "parent_source_antigen_source_org_name=like.%2Aeasles%2A"
TABLES = {"tcell": ("tcell_search", "tcell_id"),
          "bcell": ("bcell_search", "bcell_id"),
          "mhc":   ("mhc_search",   "elution_id")}
LIMIT = 500

def fetch(table, order, offset):
    url = ("https://query-api.iedb.org/%s?%s&order=%s.asc&limit=%d&offset=%d"
           % (table, ORG, order, LIMIT, offset))
    key = hashlib.sha256(url.encode()).hexdigest()[:24]
    path = os.path.join(CACHE, "%s_%s.json" % (table, key))
    if os.path.exists(path):
        return json.load(io.open(path, encoding="utf8"))["rows"], True
    out = subprocess.run(["curl", "-sS", "--fail-with-body", "--max-time", "180",
                          "-H", "Accept: application/json", url], capture_output=True)
    if out.returncode != 0:
        raise RuntimeError("curl %d: %s" % (out.returncode, out.stderr.decode()[:200]))
    rows = json.loads(out.stdout.decode())
    with io.open(path, "w", encoding="utf8") as fh:
        json.dump({"url": url, "retrieved": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
                   "n": len(rows), "rows": rows}, fh)
    return rows, False

for name, (table, order) in TABLES.items():
    allrows = []; off = 0; cached = 0
    while True:
        rows, hit = fetch(table, order, off)
        cached += 1 if hit else 0
        allrows.extend(rows)
        if len(rows) < LIMIT: break
        off += LIMIT
    ids = [r.get(order) for r in allrows]
    assert len(ids) == len(set(ids)), "%s: duplicate %s, paging is not consistent" % (table, order)
    path = os.path.join(HERE, "assays_%s.json" % name)
    with io.open(path, "w", encoding="utf8") as fh:
        json.dump(allrows, fh)
    print("%-6s %5d rows, %d distinct %s, %d pages from cache -> %s"
          % (name, len(allrows), len(set(ids)), order, cached, os.path.basename(path)))
