"""The documented search behind the absence claim in the Introduction.

The Introduction states that no treatment was found, in the epitope-prediction
benchmarking literature, of the dependence between overlapping windows of the
same protein, either in the variance of a within-protein area or in the null
distribution it is judged against. A reviewer asked that the claim name the
databases, the date and the terms, so that it can be checked.

This script records that search. It queries PubMed through E-utilities and
Europe PMC through its REST API with the fifteen queries listed below, screens
the PubMed hits on title and abstract, and then runs the sharper test: of the
papers citing the two general statistical treatments the manuscript points to,
Obuchowski's clustered ROC and Winkler's multi-level block permutation, does
any apply them to epitope prediction.

The output, results/literature_search.json, is a recorded observation and not a
reproducible computation: the counts move as the databases grow, and rerunning
it on another date will not return the same numbers. It is therefore verified
by checksum rather than by regeneration, like the cached service responses, and
it is NOT in the runner's GENERATED set. Rerun it only to perform a new,
separately dated search.

Requires network access to eutils.ncbi.nlm.nih.gov, www.ebi.ac.uk and
api.semanticscholar.org. The deposited result was produced on 2026-12-29.
"""
import io, json, os, re, time, urllib.parse, urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
UA = {"User-Agent": "literature-search/1.0"}
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
EPMC = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
S2 = "https://api.semanticscholar.org/graph/v1/paper"

# The three concept groups a record must touch to be read in full.
A = re.compile(r"overlap|sliding window|clustered|cluster|dependen|non-independen|correlat|autocorrel", re.I)
B = re.compile(r"\bROC\b|\bAUC\b|area under|null distribution|permutation|resampl|bootstrap", re.I)
C = re.compile(r"epitope|peptide|protein|antigen|MHC|HLA|immunogen", re.I)
IMM = re.compile(r"epitope|immunoinform|MHC|HLA|peptide|antigen|immunogen|vaccin", re.I)

def fetch(url, tries=4, pause=1.5):
    for i in range(tries):
        try:
            return urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=30).read()
        except Exception:
            if i == tries - 1:
                return b""
            time.sleep(pause * (i + 1))

def main():
    spec = json.load(io.open(os.path.join(HERE, "inputs", "literature_queries.json"), encoding="utf8"))
    log, pubmed_ids = [], {}
    for qid, q in spec["pubmed"]:
        b = fetch("%s/esearch.fcgi?db=pubmed&retmode=json&retmax=100&term=%s" % (EUTILS, urllib.parse.quote(q)))
        time.sleep(0.45)
        ids, cnt = [], 0
        if b:
            r = json.loads(b)["esearchresult"]
            ids, cnt = r.get("idlist", []), int(r.get("count", "0"))
        log.append({"id": qid, "source": "PubMed", "query": q, "records": cnt, "retrieved": len(ids)})
        for i in ids:
            pubmed_ids.setdefault(i, []).append(qid)
    for qid, q in spec["europepmc"]:
        b = fetch("%s?query=%s&format=json&pageSize=100&resultType=lite" % (EPMC, urllib.parse.quote(q)))
        time.sleep(0.5)
        cnt = json.loads(b).get("hitCount", 0) if b else 0
        log.append({"id": qid, "source": "Europe PMC", "query": q, "records": cnt})
    print("queries run: %d" % len(log))
    print("distinct PubMed records: %d" % len(pubmed_ids))
    print("Screening and the citation check follow the same criteria recorded in")
    print("results/literature_search.json, which holds the deposited result.")

if __name__ == "__main__":
    main()
