#!/bin/sh
# Retrieve predictions for the corrected input sampling axis, drawn from
# distinct haplotypes rather than from records.
#
# Four workers, which is the rate the service tolerated in earlier passes; six
# produced HTTP 403. Every response is cached by determinant, so the script is
# resumable: re-running it fetches only what is missing and costs nothing for
# what is already held.
#
# Expect roughly 40 minutes per class on a normal connection. Run it twice if it
# stops early; it will pick up where it left off.
set -e
here=$(cd "$(dirname "$0")" && pwd)
cd "$here"
CLASS=${1:-II}
BUDGET=${2:-5400}

want=$(python3 -c "
import json
h=json.load(open('haplotype_sequences.json'))
n=sum(len(h['proteins'][p]['sequences']) for p in ('H','F'))
panel='refset_classII.txt' if '$CLASS'=='II' else 'refset_classI.txt'
a=len({l.split(',')[0].strip() for l in open(panel) if l.strip()})
print(n*a)")
dir=$([ "$CLASS" = "II" ] && echo cache2 || echo cache)
before=$(ls $dir/*.json 2>/dev/null | wc -l | tr -d ' ')
echo "class $CLASS: $want responses wanted for the haplotype draw; $dir currently holds $before"
echo "starting four workers, budget ${BUDGET}s each"

# The class I endpoint rate-limits harder than class II. Four workers with no
# delay produced 114 failures in 540 requests on 26 December 2026, scattered so
# that no haplotype received a complete allele panel. Three workers with a delay
# is the setting that worked in earlier passes.
if [ "$CLASS" = "I" ]; then
  NW=3; DELAY=${DELAY:-2.5}
else
  NW=4; DELAY=${DELAY:-0}
fi
echo "   using $NW workers, ${DELAY}s between requests"
w=0
while [ "$w" -lt "$NW" ]; do
  NWORKERS=$NW WORKER=$w DELAY=$DELAY python3 retrieve_haplotypes.py "$CLASS" "$BUDGET" &
  w=$((w + 1))
done
wait

after=$(ls $dir/*.json 2>/dev/null | wc -l | tr -d ' ')
echo
echo "$dir now holds $after responses, $((after - before)) new this pass"
python3 - <<'PYV'
import glob, io, json, os
hap = json.load(io.open("haplotype_sequences.json", encoding="utf8"))
for cls, d in (("II", "cache2"), ("I", "cache")):
    have = {}
    for f in glob.glob(os.path.join(d, "*.json")):
        try:
            r = json.load(io.open(f, encoding="utf8"))
        except Exception:
            continue
        if (r.get("response_body") or "").split("\n")[0].startswith("allele\t"):
            have.setdefault(r["sequence_sha256"], set()).add(r["allele_requested"])
    for prot in ("H", "F"):
        shas = [e["sha256"] for e in hap["proteins"][prot]["sequences"]]
        full = sum(1 for s in shas if len(have.get(s, ())) == 27)
        print("   class %-2s %s: %d of %d drawn haplotypes have all 27 alleles" % (cls, prot, full, len(shas)))
PYV
