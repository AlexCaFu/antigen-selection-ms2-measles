# Defect register, manuscript two measles pilot

Opened 26 December 2026. Every entry is recorded whether or not a reported value
changed, and classes found clean are recorded alongside defects found.

## D1. Parser defect: allele strings carried a trailing newline into the request

Class: parser recall and silent coercion.
Found: 26 December 2026, before any number was computed.
Status: fixed, and all affected cached responses discarded.

The retrieval harness read the class I reference allele panel with
`l.split(",")[0]`. That expression is correct for the IEDB distributed file,
whose rows are of the form `HLA-A*01:01,9`, and wrong for the copy written to
this working directory, which carries one allele per line and no comma. With no
comma present, `split(",")[0]` returns the entire line including its terminating
newline, so every request was submitted with an allele string ending in a line
break.

The service accepted all 54 such requests and answered every one with HTTP 200,
a `Content-Type` of `text/tsv`, and a body reading `Invalid allele name
HLA-A*68:01` followed by a line break and ` found.`. The line break visible in
the middle of that message is the submitted newline echoed back, which is what
identified the cause.

Consequence had it not been caught: a harness that asserts on the HTTP status
would have recorded 54 successful retrievals holding zero predictions, and a
downstream aggregation over alleles would have reported an empty selected set
for both measles glycoproteins as a result rather than as a failure.

Repairs applied, both in `retrieve_mhci.py`:
1. The allele is stripped after splitting.
2. The harness now asserts that the first line of the response body begins with
   the TSV header `allele\t`, and raises otherwise. The HTTP status is recorded
   but is no longer treated as evidence that a prediction was returned.

Prose sweep required by the methods to code correspondence rule: no manuscript
text had been written at the time of the repair, so no sentence was left stale.
The harness header comment was re-read and remains accurate, since the cache is
still keyed on the determinant of the request and the run is still resumable and
idempotent. The 54 discarded cache entries were keyed on the malformed allele
strings and therefore cannot be reached by the corrected code.

## Classes checked and found clean so far

Coordinate convention. The consensus sequences were built independently from the
deposited per-sequence files and reproduce the deposited mean modal residue
frequency exactly, 0.980722 for haemagglutinin over 617 positions and 0.992057
for the fusion protein over 550, so the pilot sits on the same coordinate frame
as the conservation scores of manuscript one rather than on a frame of its own.

Off by one. A 617 residue sequence submitted at peptide length 9 returns 609
rows, and 617 minus 9 plus 1 is 609, so the window enumeration agrees with the
deposited `windows_H_w9.csv`, which holds 609 rows.

Service version. The method string is pinned as `netmhcpan_el-4.1` in every
request and recorded per record, because the response carries no version in its
body or in its headers. `netmhcpan_el-4.2` is refused by the service as an
invalid version, which fixes 4.1 as the newest reachable on this date.

## Class II arm, checks run 26 December 2026

Row counts. Every one of the 27 class II responses returned exactly 603 rows for
haemagglutinin and 536 for the fusion protein, which is 617 minus 15 plus 1 and
550 minus 15 plus 1, so the window enumeration is correct at width 15.

Response validation. All 54 class II responses were asserted against the TSV
header before use. None was malformed, so defect D1 did not recur after the
repair.

Allele panel transcription. The 27 class II reference alleles were written to
this directory and verified by comparing the sha256 of the sorted unique list
against the retrieved IEDB distribution, 81c72af6675bde484df78c1594110eb7b21e68
fa23e16139108288a904aa2315. The class I panel was verified the same way against
2ef24ad25a23b1104c6b3e6347328b581c50a2f095d636e4bc9a6b570d866559.

Concurrency. The class II retrieval was partitioned across six workers by job
index. The cache is keyed on the determinant of the request, so partitioning
cannot cause a job to be retrieved twice or skipped, and the final count of 54
distinct cache entries for 54 jobs confirms it.

## Input sampling axis, checks run 26 December 2026

Sampling is prespecified and reproducible. Ten sequences per protein were drawn
with Python's Mersenne Twister at seed 42, which is the master seed of the
deposited analysis, from the curated modal-length sets of 4,185 haemagglutinin
and 3,066 fusion records. The drawn accessions and their sha256 are recorded in
`sampled_sequences.json` before any retrieval.

Duplicate sequences counted once. Of the ten haemagglutinin draws only six are
distinct, and of the ten fusion draws only seven. The cache is keyed on the
sequence hash, so duplicates were retrieved once, and the pairwise agreement is
computed over distinct sequences rather than over draws. Reporting it over draws
would have inflated agreement by counting identical sequences as agreeing
observations.

Consensus identity. The fusion protein consensus is identical to four of the ten
drawn accessions, so for that protein the consensus is a frequently observed
real sequence and not a constructed one. The haemagglutinin consensus matched
none of its ten draws, consistent with its lower mean modal residue frequency,
0.980722 against 0.992057.

Coordinate frame. All sampled sequences are at modal length, 617 and 550, so
window starts align one to one across sequences and the selected sets are
directly comparable without realignment.

Rate limiting. The class I endpoint returned HTTP 403 under six concurrent
workers. Concurrency was reduced to three and the per-request delay raised to
2.5 seconds. Seven such failures were logged and all were retried successfully,
so no job was abandoned; completeness was asserted by requiring 27 alleles per
sequence before any statistic was computed.

## D2. The prediction service returns rows in score order, not in window order

Class: off by one and coordinate conventions, and aggregation over misaligned
records.
Found: 26 December 2026, by the independent reimplementation, before any number
reached a manuscript.
Status: the Python implementation was already correct. The first R draft was
wrong and was repaired.

The IEDB class I response is sorted by predicted score and not by position. In
40 responses checked, every one was out of ascending start order, with the first
served start values of one response being 245, 253, 102, 54, 340, 379 and so on.

The Python implementation keys every row on its own start column and is
therefore immune. The first base R draft built a window by allele matrix by
column binding each response in the order served, which silently paired the
window at row 1 of one allele with a different window at row 1 of another. It
produced a median aggregation Jaccard of 1.0000 and a threshold Jaccard of
0.3121 for haemagglutinin, against the correct 0.2432 and 0.5217.

The error is of the kind that does not announce itself: both wrong values are
plausible, the selected sets had sensible sizes, and no exception was raised.
Nothing but a comparison against a second implementation would have caught it.

Repair: rows are ordered by their start column before any matrix is formed, in
both implementations, and the ordering is asserted rather than assumed.

## Cross-language verification, 26 December 2026

Every headline quantity was recomputed in base R 4.3.3 on Linux x86_64, with no
package loaded and with a JSON reader written for the purpose that shares no
code with the Python implementation. All values agree exactly at the precision
reported.

Consensus mean modal residue frequency: 0.980722 and 0.992057.
Class I at window 9, haemagglutinin: distinct percentile fraction 0.2397,
distinct raw score fraction 0.6305, aggregation Jaccard 0.2432, threshold
Jaccard 0.5217. Fusion: 0.2675, 0.6734, 0.2632, 0.4897.
Class II at window 15, haemagglutinin: 0.2255, 0.4677, 0.1795, 0.3887. Fusion:
0.2295, 0.4459, 0.2059, 0.3987.
Input sampling, class I: haemagglutinin median pairwise Jaccard 0.7391 over six
distinct sequences, range 0.6071 to 0.9048. Fusion 0.8636 over seven, range
0.7917 to 1.0000.
ESM-2 window 9 mean: distinct window-score fraction 1.0000 for all four
checkpoints on both proteins; model size median Jaccard 0.4815 for
haemagglutinin, range 0.3333 to 0.5385, and 0.1943 for fusion, range 0.0811 to
0.5385.

The R script and its executed output are deposited under `R/`. The Python side
ran on Linux aarch64 and on Linux x86_64; a macOS run remains outstanding as the
second platform required by the brief.

## D3. Query API paging without an order clause, 26 December 2026

Class: records counted more than once, and arbitrary ordering.

While assembling the external label set, two identical requests to the IEDB
query API epitope_search endpoint, differing only in that neither specified an
order, returned different first records: structure_id 86 on one call and 281 on
another. Paging such a query with limit and offset would therefore have
duplicated some records and dropped others, silently.

The service refuses the combination itself. A request carrying offset without
order is rejected with HTTP 400 and the message that the query appears to
include an offset parameter without an order parameter, and that the query was
not sent to the API. The retrieval in `iedb_epitopes/retrieve_epitopes.py` was
amended to carry `order=structure_id.asc`, after which 1,535 records returned
with 1,535 distinct structure identifiers.

Impact on reported values: none, because no value was computed before the order
clause was added. Recorded because a client that paged this endpoint without the
guard, or any endpoint lacking the guard, would produce a corrupted set with no
error raised.

## D4. The Python implementation of the decomposition was absent from the deposit

Class: result file not traceable to versioned code.

An inventory of deposited code on 26 December found that the only deposited
script computing the decomposition was `R/verify_all.R`. The Python side existed
solely as `results/figure_inputs.json` and the figure scripts that read it, so
the two-implementation claim had, at that moment, one deposited implementation.
The folder has a prior history of loss: the record of 23 December notes that
every file delivered on 4 and 5 December was absent from it by 23 December.

Repaired by writing `decomposition.py` from the written specification rather
than by transcribing the R source, so that agreement between the two is evidence
of correctness and not of shared lineage. It reproduces every headline quantity:
74 comparisons against the stored artefacts with 0 disagreements, logged in
`results/implementation_comparison.json`, and the four printed arm summaries in
`R/r_verification_output.txt` match it exactly. The R side is compared against
its stored output rather than re-executed, because Rscript is not available in
the shell used on 26 December.

## Analyst choices recorded for the external validity benchmark

Two choices in `iedb_epitopes/external_validity.py` determine the result and are
stated rather than defaulted.

The label rule. Under a permissive rule, counting a window positive if any assay
on it was positive, the base rate is 0.8760 for haemagglutinin and 0.7588 for
fusion, which leaves no headroom to discriminate. The unambiguous rule, which
requires every assay on a window to agree, was used instead: 42 positive and 16
negative windows for haemagglutinin, 64 and 48 for fusion, with 71 and 87 mixed
windows excluded.

The ESM-2 orientation. Windows with higher pseudo-likelihood are treated as
selected, matching the convention in the deposited R implementation. Reversing
the orientation returns one minus every reported AUC, which would move ESM-2
650M on the fusion protein from 0.6904 to 0.3096. The orientation is therefore
load-bearing and is to appear in the Methods.

## D5. The deposited R script could not run against the deposited layout

Class: deposited artefact not executable as deposited.

Found 26 December 2026, when `run_verification.sh` was executed on the author's
macOS machine for the first time. The run failed at the first file read with
"cannot open file 'measles_consensus.json'".

Two separate faults were present.

The appended external-validity block, written the same day, used paths of the
form `../iedb_epitopes/...` on the assumption that the script runs from inside
`R/`. The runner did `cd R` before invoking it, which was consistent, but the
original body of the script used bare paths such as `measles_consensus.json`,
`sampled_sequences.json` and `cache`, which assume the deposit root. The two
halves of one file disagreed about the working directory.

The original body also read `esm_scores.json` at the root, while that file is
deposited at `esm_arm/esm_scores.json`. The script would therefore have failed at
its ESM-2 section even when run from the root. The R output stored in the
deposit was produced in a working directory where that file sat flat, a layout
that the deposit does not reproduce. The cross-language verification was
therefore not reproducible by a third party from the deposit alone, which is the
only purpose depositing it serves.

Impact on reported values: none. Every value the R script printed when it last
ran remains in agreement with the Python implementation, and the 74-point
comparison passes. What failed was reproducibility of the check, not the check.

Repair: every path in `R/verify_all.R` now resolves against the script's own
location, taken from the `--file=` argument, so the script runs from any working
directory. No bare relative path remains in it.

A second fault in the same runner is repaired alongside. The manifest covered
files that the verification itself writes, so the first macOS run reported
`R/r_verification_output.txt` and `R/verify_all.R` as changed, which is true and
uninformative. The manifest now covers inputs and code only, 821 files, and the
five generated artefacts are excluded and listed explicitly in both the runner
and the generator.

## Platform record, 26 December 2026

The Python reference implementation has now run on three platforms: Linux
aarch64, Linux x86_64, and macOS on Darwin arm64 under Python 3.9.6. The macOS
run reproduced every quantity exactly, including the bootstrap confidence
intervals of the external validity arm, so the bootstrap is deterministic across
operating system, processor architecture and interpreter minor version at a fixed
seed. The second-platform requirement of the brief is met for the Python side.

The base R reimplementation has not yet completed on macOS. R on the author's
machine is version 4.6.1, not the 4.3.3 under which the earlier Linux comparison
was run, so when the macOS run succeeds the register and the Methods must name
which R version produced which comparison rather than stating one version for
both.

## D6. The path helper collided with a variable of the same name

Class: silent coercion and scope, found by execution on a second platform.

The repair for D5 introduced a helper named `P` to resolve paths against the
script's own location. The original body of the script assigns `P <- list()` at
top level inside the input sampling section, at what is now line 75, which
destroys that binding for everything that follows.

The failure mode is worth recording because it does not read as a name
collision. R reports `could not find function "P"` rather than a type error,
because when resolving a call it searches for a function binding and skips
bindings that are not functions. Having found a list where the function was, it
reported the function as absent.

Observed on macOS on 26 December 2026. The class I arm, the class II arm and the
class I input sampling axis completed and agreed with the Python implementation
before the script reached the ESM-2 section and halted.

Repair: the helper is renamed `fpath`, with nine call sites, and no call to `P`
remains in the script.

## D7. Streaming output into a cloud-synced folder

Class: environment, not analysis.

The runner piped the R output through `tee` into
`R/r_verification_output.txt`, which lies inside a OneDrive-synced directory.
Every incremental write failed with "Operation timed out", so the log was not
written even though the computation proceeded and printed to the terminal.

Repair: the R output is captured to a temporary file outside the synced
directory, printed, and copied into place in one write at the end. The runner
also propagates a non-zero exit status from R instead of discarding it, which
the pipe through `tee` had masked.

## Agreement established before the halt, 26 December 2026, macOS

Base R 4.6.1 on Darwin arm64 reproduced, in agreement with the Python reference
implementation to the precision printed: class I haemagglutinin at 609 windows
over 27 alleles with distinct percentile fraction 0.2397, distinct raw fraction
0.6305, aggregation Jaccard 0.2432 and threshold Jaccard 0.5217; class I fusion
at 542, 0.2675, 0.6734, 0.2632 and 0.4897; class II haemagglutinin at 603,
0.2255, 0.4677, 0.1795 and 0.3887; class II fusion at 536, 0.2295, 0.4459,
0.2059 and 0.3987; and the class I input sampling axis at 0.7391 over six
distinct haemagglutinin sequences, range 0.6071 to 0.9048, and 0.8636 over seven
fusion sequences, range 0.7917 to 1.0000.

The ESM-2 axis, the class II input sampling axis and the external validity arm
remain unverified by the second implementation.

## Seed stability of the external validity intervals, 26 December 2026

The project convention is that a result which moves with the random seed is not
a result. The point estimates here are deterministic, so only the bootstrap
intervals can move. Every interval was recomputed at seeds 42, 43, 44, 2026 and
1, with 2,000 resamples each, in `iedb_epitopes/seed_stability.py`.

The script uses the mid-rank form of the tie-aware statistic for speed. It is
not trusted on algebraic grounds: it asserts equality with the pairwise form of
`external_validity.py` to within 1e-12 for every method on both proteins before
any interval is reported, and that assertion passed for all fourteen
method-protein combinations.

Bound spreads across the five seeds range from 0.0039 to 0.0193, against interval
widths of roughly 0.19, so Monte Carlo error on the bounds is an order of
magnitude smaller than the intervals themselves.

Every qualitative conclusion survives every seed. On the fusion protein the lower
bound for the minimum percentile rank stays between 0.6623 and 0.6691 and the
650M checkpoint between 0.5882 and 0.5970, both above 0.5 at every seed, while
the 8M and 35M checkpoints span 0.5 at every seed. On haemagglutinin every
interval spans 0.5 at every seed, so the underpowered verdict is seed-stable
rather than an artefact of one draw.

One claim is weaker than the others and is to be written as such. The 150M
checkpoint on the fusion protein has a lower bound between 0.5163 and 0.5267. It
excludes chance at every seed, but by a margin of between 0.016 and 0.027, so it
is a marginal exclusion and not a secure one. The 650M result does not depend on
it.

## Cross-language verification completed, 26 December 2026, macOS

The base R reimplementation ran to completion on Darwin arm64 under R 4.6.1,
against the Python reference implementation under Python 3.9.6 on the same
machine. The comparison is executed by `compare_r_output.py`, which parses the R
log and checks it against the deposited Python result files, so the agreement is
an executed test rather than a reading.

Seventy-six deterministic quantities were compared at the four decimal places R
prints, with no disagreement. They cover both predictor arms, the resolution
measures on the percentile and raw scales, the aggregation and threshold
agreements, both input sampling axes with their medians, minima and maxima, the
ESM-2 model size axis, and the resolution and area under the curve of all seven
scoring configurations on both proteins in the external validity arm.

Twenty-eight bootstrap interval bounds were compared differently, because they
cannot agree exactly: the two implementations draw from different random number
generators, so each bound is a separate Monte Carlo estimate of the same
quantity. Each was checked against the seed to seed envelope measured by
`seed_stability.py`. The largest deviation between the two implementations is
0.0104, on the lower bound for the 35M checkpoint on haemagglutinin, against a
seed envelope of 0.0179 for that bound. No bound deviates by more than its
envelope. The largest envelope across all bounds is 0.0193.

Three quantities were verified by the second implementation for the first time
in this run: the class II input sampling axis, which returns 0.7500 over six
distinct haemagglutinin sequences and 1.0000 across all 21 fusion pairs; the
ESM-2 model size axis at 0.4815 and 0.1943; and the whole external validity arm.

The platform record now reads: Python on Linux aarch64, Linux x86_64 and Darwin
arm64; base R on Linux x86_64 under 4.3.3 and on Darwin arm64 under 4.6.1. The
second-platform requirement of the brief is met for both implementations. Where
the manuscript states an R version it must name which version produced which
comparison.

One observation that is not a defect. On haemagglutinin the R intervals for the
35M and 650M checkpoints are identical at 0.3214 to 0.6592. With 42 positive and
16 negative windows the statistic moves in steps of 1 in 672, roughly 0.0015, so
two methods with areas of 0.4940 and 0.4896 can share bootstrap quantiles. This
is granularity in a small sample, not a copied value, and both areas differ and
were checked separately.

## D8. Three groups of numbers were inherited from a previous session and were wrong

Class: external identifiers and counts assumed rather than verified; a value
restated across sessions without being re-derived.

The correspondence audit of the first Methods draft listed these numbers as
traceable to no deposited result file. Re-deriving them showed that two of the
three groups were not merely undeposited but incorrect.

Allele vocabulary. The draft stated 10,390 allele strings for netmhcpan_el-4.1,
2,928 for netmhcpan_el-4.0, 7,638 for netmhciipan_el-4.3 and 5,632 for
netmhciipan_el-4.1. Re-probing the interface and excluding the header line
"Available allele names:" gives 10,388, 2,926, 7,636 and 5,630. Every one of the
four was exactly two too high, which is the signature of a counting convention
rather than a change in the service. The probe is now deposited as
results/version_probe.json, carrying the SHA-256 of each response body, and
records that netmhcpan_el-4.2 and netmhciipan_el-4.4 are refused as invalid
versions.

The first run of that probe was itself wrong and was caught before any value was
taken from it. It passed species=human to the class II endpoint, which answers
"species is not a valid option" in three lines. Treating a refusal as a
vocabulary listing would have reported three alleles for both class II versions.
The probe now sends species only to the class I endpoint and classifies that
message as a refusal.

Training-set overlap labels. The draft stated 2 binding-affinity entries, 5
eluted-ligand positives and 24 decoys for haemagglutinin, and 1, 1 and 51 for
fusion protein. The deposited figures/src/leak_positions.json gives 1, 5 and 24
for haemagglutinin and 0, 1 and 51 for fusion. The draft's own triples summed to
31 and 53 against stated totals of 30 and 52, so each was internally
inconsistent and the inconsistency was visible without any external check.

Training corpus totals. The draft stated 208,093 binding-affinity and
12,868,293 eluted-ligand measurements, a total of 13,076,386, and a shortfall of
168,826 against the published figure. The corpus is not redistributed with this
analysis and those counts cannot be re-derived from the deposit, so the
sentences were removed rather than carried unverified. The leakage results
themselves are unaffected, because the overlapping windows and their labels are
deposited.

Impact on reported results: none. No decomposition value, external validity
value or figure depends on any of these numbers. What they affected was the
accuracy of the Methods and the provenance of the Results.
