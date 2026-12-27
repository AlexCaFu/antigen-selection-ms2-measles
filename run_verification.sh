#!/bin/sh
# Run both implementations and compare them. Requires only base R and Python 3,
# with no installed packages. Safe to run from any working directory.
#
# The manifest is checked before the run and covers inputs and code only. Files
# this script writes are excluded from it, because a manifest that a run
# verifies cannot also cover that run's own outputs.
set -e
here=$(cd "$(dirname "$0")" && pwd)
cd "$here"
echo "platform: $(uname -s) $(uname -m)"
echo "python:   $(python3 --version 2>&1)"
echo "R:        $(Rscript --version 2>&1 | head -1)"
echo
echo "== manifest check on inputs and code"
python3 - <<'PYV'
import hashlib, io, os
GENERATED = {"MANIFEST.sha256", "R/r_verification_output.txt",
             "predeposit_verification.txt",
             "results/decomposition_python.json",
             "results/external_validity_classII.json",
             "results/implementation_comparison.json",
             "results/seed_stability_classII.json",
             "results/r_python_comparison.json",
             "results/version_probe.json",
             "results/label_summary.json",
             "results/region_level.json",
             "results/holm_external_validity.json",
             "results/detectable_effect.json",
             "results/sampling_comparison.json",
             "results/sampling_uncertainty.json",
             "results/model_size_axis.json"}
n = bad = missing = 0
for line in io.open("MANIFEST.sha256", encoding="utf8"):
    h, rel = line.rstrip("\n").split("  ", 1)
    if rel in GENERATED:
        continue
    if not os.path.exists(rel):
        missing += 1; print("   MISSING", rel); continue
    n += 1
    if hashlib.sha256(io.open(rel, "rb").read()).hexdigest() != h:
        bad += 1; print("   CHANGED", rel)
print("   %d files checked, %d changed, %d missing" % (n, bad, missing))
PYV
echo
echo "== python reference implementation"
python3 decomposition.py
echo
echo "== python external validity"
python3 iedb_epitopes/external_validity.py
echo
echo "== python seed stability of the external validity intervals"
python3 iedb_epitopes/seed_stability.py
echo
echo "== python multiplicity, Holm within each protein family"
python3 iedb_epitopes/holm_family.py
echo
echo "== python detectable effect, from the permutation null"
python3 iedb_epitopes/detectable_effect.py
echo
echo "== python label summary"
python3 iedb_epitopes/label_summary.py
echo
echo "== python residue-level recomputation of every axis"
python3 region_level.py
echo
echo "== python input sampling, record draw against haplotype draw"
python3 sampling_comparison.py
echo
echo "== python input sampling uncertainty, resampling sequences"
python3 sampling_uncertainty.py
echo
echo "== python model size axis, with its consensus consistency check"
python3 esm_arm/model_size_axis.py
echo
echo "== python provenance counts stated in the Methods"
python3 provenance_counts.py
echo
echo "== python external labels rebuilt per assay family, with the MHC class"
python3 iedb_epitopes/build_labels_stratified.py
echo
echo "== python external agreement by assay family, window and tile units"
python3 iedb_epitopes/external_validity_stratified.py
echo
echo "== python claim and design audit quantities, gates 1, 3 and 10"
python3 iedb_epitopes/claim_design_audit.py
echo
echo "== python which step of the label rebuild moves the estimate"
python3 iedb_epitopes/label_construction_decomposition.py
echo
echo "== python external benchmark matched to the assayed HLA molecule"
python3 iedb_epitopes/allele_matched_external.py
echo
echo "== python external arm at the residue-disjoint unit"
python3 iedb_epitopes/external_thinned.py
echo
echo "== python manuscript figures"
python3 figures/src/make_figures.py
echo
echo "== base R reimplementation"
# The output is written to a temporary file and copied into place once. Streaming
# it into the folder with tee fails on a cloud-synced directory, where each
# incremental write can time out.
rout=$(mktemp "${TMPDIR:-/tmp}/rverify.XXXXXX")
Rscript R/verify_all.R > "$rout" 2>&1 || rstatus=$?
cat "$rout"
cp "$rout" R/r_verification_output.txt
rm -f "$rout"
if [ -n "${rstatus:-}" ]; then
  echo "   base R exited with status $rstatus, see above"
  exit "$rstatus"
fi
echo
echo "== implementation comparison, python against stored artefacts"
python3 compare_implementations.py
echo
echo "== implementation comparison, base R against python"
python3 compare_r_output.py
