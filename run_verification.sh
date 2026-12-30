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
             "results/detectable_convergence.json",
             "results/prose_support_counts.json",
             "results/pooled_provenance.json",
             "results/interfamily_overlap.json",
             "results/review_sensitivities.json",
             "results/m5_label_sensitivity.json",
             "results/vaccine_strain_mapping.json",
             "results/dependence_and_resampling.json",
             "results/estimator_sensitivity.json",
             "results/estimator_pooled_arm.json",
             "results/sampling_comparison.json",
             "results/haplotype_diversity.json",
             "results/sampling_uncertainty.json",
             "results/model_size_axis.json",
             "results/consensus_vs_uniprot.json"}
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
# Superseded by iedb_epitopes/detectable_convergence.py below, which locates the
# same boundary by bisection at a far larger draw count. No value from this file
# is cited in the manuscript. It is still produced so the deposit keeps the
# record of what the earlier estimate was (D62).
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
python3 haplotype_diversity.py
echo
echo "== python input sampling uncertainty, resampling sequences"
python3 sampling_uncertainty.py
echo
echo "== python model size axis, with its consensus consistency check"
python3 esm_arm/model_size_axis.py
echo
echo "== python consensus against the UniProt reference entries"
python3 consensus_vs_uniprot.py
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
# the same arm on hemagglutinin, testable in the antibody family once the assay host
# is restricted to human (D48)
PROT=H python3 iedb_epitopes/external_thinned.py
# controls for the central claim: the pooled set at the residue class unit, and every
# panel molecule scored alone. Added after the v5 review found both were missing.
python3 iedb_epitopes/central_claim_controls.py
# what the design can and cannot detect: the tie floor on the attainable p value, and
# the detectable area at 80 percent power at the observed class sizes.
python3 iedb_epitopes/design_sensitivity.py
# separates label construction from sample size in the detection gap (D46)
REPS=500 python3 iedb_epitopes/construction_vs_power.py
# D62. The detectable areas above come from a critical value at 20,000 draws and
# an 80 percent crossing interpolated on a grid 0.05 wide, which sits above the
# true crossing because the power curve is concave there. This recomputes the
# boundary by bisection at 200,000 null draws and 60,000 replicates per point,
# across three seeds, after first reproducing the deposited critical values with
# a standard library reimplementation as a gate. One family per invocation,
# accumulated into one file. These are the values section 5 reports.
rm -f results/detectable_convergence.json
for fam in mhc_classII_binding tcell_classII bcell_linear "bcell_linear (H)"; do
  python3 iedb_epitopes/detectable_convergence.py "$fam"
done
# D59. The counts behind two Methods sentences: the cardinality of the assay
# name field, the rounding of the reported percentile rank, and the width of the
# distribution the per-residue ESM-2 score is read from.
python3 iedb_epitopes/prose_support_counts.py
# D71. Source provenance of the pooled arm, which gate 3 never recorded, and the assay
# composition of the labels the class requirement removes.
python3 iedb_epitopes/pooled_provenance.py
# Overlap between the three family label sets, which the decomposition did not measure:
# it is what makes the separation rule of section 2.8 a measured fact.
python3 iedb_epitopes/interfamily_overlap.py
# Review checks (M5, M6, M8, M9): the positive inclusion list and two alternative label
# rules, the vaccine strain mapping, leave one reference out, and class resampling.
python3 iedb_epitopes/review_sensitivities.py
python3 iedb_epitopes/m5_label_sensitivity.py
python3 iedb_epitopes/vaccine_strain_mapping.py
python3 iedb_epitopes/dependence_and_resampling.py
# The two language model estimators compared (M7): selection agreement and class medians
# against the families, and the pooled arm where the largest checkpoint reaches a
# surviving value. The percentile rank configurations are the control: they must not move.
python3 iedb_epitopes/estimator_sensitivity.py
python3 iedb_epitopes/estimator_pooled_arm.py

echo "== derived deposits: per-locus medians and the low-draw Monte Carlo range"
python3 locus_summary.py
python3 iedb_epitopes/mc_error_check.py

echo "== control: the pooled arm under the same host rule as the family arms"
python3 iedb_epitopes/pooled_host_control.py   # 500 is the replicate count the manuscript cites; the script's own default is lower
echo
echo "== python manuscript figures"
python3 figures/src/make_figures.py

# The manuscript references ../figures_v4/, not figures/. Copying is not optional:
# a figure left behind there lags the labels it was drawn from, silently.
echo "== syncing the manuscript figure copies"
python3 - <<'SYNC'
import hashlib, os, shutil
src, dst = "figures", os.path.join("..", "figures_v4")
if not os.path.isdir(dst):
    print("   no ../figures_v4 beside the deposit, nothing to sync"); raise SystemExit(0)
def h(p): return hashlib.sha256(open(p, "rb").read()).hexdigest()
changed = []
for f in sorted(os.listdir(src)):
    if not (f.startswith("fig") and f.endswith(".png")): continue
    a, b = os.path.join(src, f), os.path.join(dst, f)
    if not os.path.exists(b) or h(a) != h(b):
        shutil.copy2(a, b); changed.append(f)
print("   %d figure(s) refreshed in ../figures_v4" % len(changed))
for f in changed: print("     " + f)
SYNC
echo
echo "== base R reimplementation"
# The output is written to a temporary file and copied into place once. Streaming
# it into the folder with tee fails on a cloud-synced directory, where each
# incremental write can time out.
# The deposited R output is evidence. It is replaced only by a successful run: a
# machine without R previously overwrote a real 33 line verification with the single
# line "Rscript: not found", and that failure was committed. See D51.
if ! command -v Rscript >/dev/null 2>&1; then
  echo "   Rscript not found on this machine."
  echo "   The deposited R/r_verification_output.txt is left untouched, and"
  echo "   compare_r_output.py below checks python against it."
  echo "   To regenerate it, run this script where R is installed."
else
  rout=$(mktemp "${TMPDIR:-/tmp}/rverify.XXXXXX")
  Rscript R/verify_all.R > "$rout" 2>&1 || rstatus=$?
  cat "$rout"
  if [ -n "${rstatus:-}" ]; then
    echo "   base R exited with status $rstatus, see above"
    rm -f "$rout"
    exit "$rstatus"
  fi
  cp "$rout" R/r_verification_output.txt
  rm -f "$rout"
fi
echo
echo "== implementation comparison, python against stored artefacts"
python3 compare_implementations.py
echo
echo "== implementation comparison, base R against python"
python3 compare_r_output.py
