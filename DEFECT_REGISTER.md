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

Impact. Three values printed in the draft were wrong and are corrected: the
four allele vocabulary counts and the two training-overlap label triples. No
decomposition value, external validity value or figure depends on any of them,
so no result changed. The manuscript counts this entry among the three defects
that changed a reported value, the others being D10 and D11, and that count
refers to values printed in the manuscript rather than to results.

## D9. A retrieval constraint described as a curation step, recurring

Class: filter attributed to the wrong stage. This is defect class 5 of the
companion manuscript, occurring again in the same place.

The Methods stated that sequences were "reduced to the modal length observed in
each collection", with 617 and 550 residues given as measured modes. Neither is
true. The length was fixed inside the retrieval query by an SLEN term, so the
collections arrive length-selected: all 4,185 haemagglutinin records are exactly
617 residues and all 3,066 fusion records exactly 550, one distinct length in
each. A real retrieval would show a length distribution.

The symptom is the one the companion register predicts for this class: a
downstream filter that removes nothing. It removed nothing because the
constraint had already been applied upstream.

Found 26 December 2026, from the companion manuscript's citation document, and
confirmed against the deposited sequence files before the text was changed. No
reported value is affected, because every analysis used the length-selected
collections throughout. The Methods now state that the lengths are prespecified
reference lengths, that an unconstrained retrieval has not been run, and that
the collections should be read as length-selected at source.

## D10. The input sampling axis drew records, not haplotypes

Class: aggregation over non-independent units.

The axis drew ten sequences at random from each collection and treated the
distinct ones as independent real sequences. The collections are heavily
redundant: haemagglutinin holds 1,023 distinct sequences among 4,185 records
with the commonest haplotype appearing 1,209 times, and fusion protein holds
287 among 3,066 with the commonest appearing 690 times. Drawing records
therefore draws the same sequence repeatedly, and the axis measures agreement
between near-copies.

The consequence is directional and favours the manuscript's own conclusion. The
argument compares analyst-controlled axes against data-controlled axes. An
inflated data axis widens the gap the paper reports. The exactly invariant class
II fusion result, 1.0000 across all 21 pairs, is the value most exposed.

A uniform draw over the distinct set was taken at the same seed for comparison.
It shares no haplotype with the record draw: the record draw landed on common
haplotypes, with 1,209 and 690 records behind some of them, while the uniform
draw landed almost entirely on singletons. The two are different samples of the
same collection, and both will be reported so that the size of the confound is
visible rather than silently removed.

Retrieval for the corrected axis is in progress. Until it completes, the claim
that analyst conventions move selection more than the data does is withdrawn.

## D11. The external validity family had no multiplicity control

Class: multiplicity across a family of tests.

Table 1 reported seven scoring configurations on each of two proteins, each with
its own interval, and the text asserted that particular configurations exclude
chance. Family-wise error was uncontrolled.

Corrected in `iedb_epitopes/holm_family.py` by a label permutation test, 10,000
permutations at seed 42, using the same tie-aware statistic throughout, with
Holm applied within each protein's family of seven. Deposited at
`results/holm_external_validity.json`.

On fusion protein four configurations survive: the minimum percentile rank at
area 0.7656 and Holm-adjusted p 0.0007, the count of alleles below rank 10 at
0.7555 and 0.0007, the median percentile rank at 0.7354 and 0.0010, and the ESM-2
650M checkpoint at 0.6904 and 0.0028. The 150M checkpoint does not survive, at
area 0.6289 and Holm-adjusted p 0.0621, although its uncorrected interval
excluded 0.5. On haemagglutinin nothing survives, with every adjusted p at
1.0000, which agrees with that arm being underpowered.

The claim that external agreement scales with model capacity therefore rests on
the 650M checkpoint alone. The ascending sequence 0.5296, 0.5514, 0.6289 and
0.6904 remains monotone and only its endpoint is significant after correction.

## D12. A search that silently under-matched, committed while checking for another defect

Class: parser recall.

A check for whether a Methods correction had been written searched the
manuscript for "prespecified reference lengths" and returned zero, which was
read as the edit having been lost. The phrase wraps across a line break in the
file, so the search could not match it. The edit was present. This is defect
class 8 of the companion register, a word-boundary search that cannot match what
it is looking for, and it briefly produced a false report of data loss in a
folder with a real history of it.

## D13. The verification runner did not run most of the analyses, and three deposited scripts could not run at all

Class: result file not traceable to a runnable generator; deposited artefact not
executable as deposited. Found by the correspondence audit of manuscript v2,
26 December 2026.

The Data Availability Statement claims the deposit reproduces every reported
quantity through `run_verification.sh`. It did not. The runner invoked
`decomposition.py`, `external_validity.py`, `seed_stability.py`, the base R
implementation and the two comparison scripts, and nothing else. Table 2, the
residue-level values throughout section 3.2, the record against haplotype
comparison in section 3.3, the Holm column of Table 1, the detection thresholds
and the whole model size axis of section 3.5 would not have been regenerated by
anyone following the stated instruction.

Three scripts carried paths that exist only in the environment where they were
first written: `esm_arm/score_esm.py` read the consensus from a container upload
directory, and `esm_arm/score_haplotypes.py` and `esm_arm/model_size_axis.py`
read inputs from that directory and wrote outputs to a container home directory.
None could run from the deposit. This is D5 recurring in a different arm.

Repaired. Every path now resolves against the script's own location, and
`model_size_axis.py` was re-executed from the deposit, reproducing the consensus
check at 0.4815 and 0.1943 and every haplotype value. The runner now executes
thirteen analysis steps covering every quantity the manuscript reports, and the
six additional generated result files are excluded from the manifest by name.

Impact on reported values: none. Every value was correct; what failed was the
claim that a reader could regenerate them.

## D14. A detection threshold reported without naming the configuration that produced it

Class: one quantity computed by several runs, reported without its setting.

The permutation detection threshold depends on the tie structure of the score it
is computed for, and two were computed: the minimum percentile rank and the
fully resolving ESM-2 650M checkpoint. Under Holm these differ, at 0.7217 against
0.7292 for haemagglutinin and 0.6491 against 0.6481 for fusion protein. The
manuscript quoted the minimum percentile rank values in four places without
saying so, so a reader checking against the other row in the deposited file would
find a mismatch and would be right to report one.

Repaired by naming the configuration at every occurrence and giving the 650M
values alongside. No conclusion turns on the choice: the ESM-2 150M observed area
of 0.6289 falls below both fusion thresholds, and every haemagglutinin area falls
below both of that arm's.

This is the failure mode the audit procedure warns about directly. A value
computed at two settings is not a defect. A value reported without naming its
setting is, and the fix is a clause rather than a change to either number.

## D15. Training-set overlap audited against the wrong predictor class

Class: leakage between selection and evaluation.

Section 3.6 reports that 30 of 609 haemagglutinin windows and 52 of 542 fusion
windows appear verbatim in the NetMHCpan-4.1 training data, and argues from the
label composition that most of the overlap trained the predictor to reject those
peptides. NetMHCpan-4.1 is the class I predictor, and 609 and 542 are nine-mer
window counts for sequences of 617 and 550 residues.

The external validity arm, which carries the manuscript's claim about agreement
with experiment, is class II: fifteen-mer windows, 603 and 536 of them, scored
with netmhciipan_el-4.3. No class II training corpus is present in the deposit,
so the overlap between the benchmark's 64 positive and 48 negative fusion
fifteen-mers and the NetMHCIIpan-4.3 training data has not been measured.

The defence offered against memorisation therefore does not cover the arm that
needs it. Found by an adversarial review of the claim and design, verified
against figures/src/fig5.py, figures/src/fig34.py and the absence of any class II
training file in the deposit.

Impact: section 3.6 must be restated as a class I observation, and either the
class II overlap must be measured and the area recomputed on the non-overlapping
subset, or the external section must say that contamination of the labels by the
predictor's training data was not excluded.

## D16. Stale sampling block in results/region_level.json

Class: records counted more than once, superseded result retained.

region_level.py recomputes the input sampling axis from the prediction caches and
reports n_distinct_sequences of 6 for haemagglutinin and 7 for fusion protein,
which is the record draw that D10 superseded. Table 2 of the manuscript correctly
reports the haplotype draw at 10 sequences and 45 pairs, taken from
results/sampling_comparison.json, so no reported number is wrong.

The deposited file nonetheless disagrees with the manuscript for the same axis,
including a class II fusion median of 1.0000 against the reported 0.9091. A
reader reconciling Table 2 against the deposit will find the conflict.

Impact: no reported value changes. region_level.py must either take the
haplotype draw or state in its output that its sampling block is the superseded
record draw retained for comparison.

## D17. The ESM-2 estimator is misnamed in the manuscript and in the code

Class: external definitions assumed rather than verified.

esm_arm/score_esm.py opens with the comment "Wild-type marginal per-residue
scoring with ESM-2" and the manuscript says the checkpoints were scored "using
the wild-type marginal at each position". The code performs one forward pass on
the unmasked sequence, takes a log softmax over the vocabulary and reads out the
log probability of the residue that is actually present at each position. The
window score is the mean of those values.

That is not the wild-type marginal as defined in the ESM-1v work, which is the
difference between the log probability of a substituted residue and that of the
wild-type residue at a mutated position. No substitution is scored here, so the
subtracted term does not exist. It is also not a pseudo-log-likelihood, which
requires masking the position being scored; here the position is visible to the
model when its own probability is read out, and the inflation this produces falls
entirely on the quantity being averaged rather than cancelling in a difference.

Found by a protein language model specialist review of the estimator and verified
against esm_arm/score_esm.py lines 32 to 41, which contain no masking step.

Impact: no computed value changes, because the code did what the code says it
does. Every description of the estimator changes, in the manuscript, in the code
comment and in the deposit README. In a manuscript whose argument is that
unreported procedural choices change results, an estimator named after a
different estimator is a defect of the kind the paper exists to criticise, and a
referee who knows the ESM-1v definitions will find it in the first reading.

Related, not yet a defect: the score is negated so that lower means better, which
encodes the hypothesis that experimentally recognised windows are more
evolutionarily typical than unrecognised ones. The stated rationale in the code
is orientation matching with a percentile rank. Two of the four fusion areas,
0.5296 and 0.5514, lie close to 0.5, where the sign convention decides whether
the value reads as weak signal or weak anti-signal. The direction must be
declared as fixed in advance or the areas reported as two-sided.

## D18. The first block-level recomputation defined the unit from the outcome

Class: leakage between the definition of the analysis unit and the quantity tested.

The claim and design audit first recomputed the external validity family on blocks
defined as maximal runs of same-labelled overlapping windows. That makes the
clustering unit a function of the labels under test. Every block is label-pure by
construction, boundary regions are split into many small blocks, and the block
means carry the score variation at epitope boundaries rather than within regions.
On fusion protein this gave an area of 0.6713 for the minimum percentile rank and
no configuration surviving Holm, which was reported to the corresponding author
as the finding that nothing survives the change of aggregation level.

That result is an artefact of the unit definition. Recomputed on geometric tiles,
non-overlapping runs of fifteen consecutive window starts so that no two tiles
share a residue, with each tile's label set by a majority rule fixed in advance,
the minimum percentile rank gives a median area of 0.8375 across the fifteen tile
phases, range 0.7981 to 0.9234, and the three supervised configurations survive
Holm. Haemagglutinin stays null, medians 0.4583 to 0.6250 across phases and
widths. ESM-2 at 650M parameters gives a median of 0.7421 across phases at width
fifteen and higher at greater widths.

Found by a statistical methodology review which noted that outcome-defined
clustering is visible to any careful reader. Verified by recomputation across
tile phase, tile width and two label rules.

Impact: the central external validity result changes direction. Agreement with
experiment at a unit that respects window overlap is stronger than at the window
unit, not weaker. The error was the auditor's, not the manuscript's, and no
deposited manuscript value was wrong on this point.

Consequent requirement: a single tiling is an arbitrary choice, and the
phase-to-phase range is wide. Every tile-level area must be reported as the
median across all phases with its range, and tile construction must be named as a
further analyst degree of freedom rather than a neutral correction.

## D19. The class II external label set is not a class II label set

Class: external records assumed rather than verified; aggregation over
incommensurable groups.

iedb_epitopes/build_labels.py selects records by two criteria only,
structure_type equal to "Linear peptide" and linear_sequence_length equal to 15,
then pools every qualitative measure attached to the structure into one positive
and negative tally. No filter on MHC class and no filter on assay family appears
anywhere in the file, although its header states that it builds "the external
experimental label set for class II windows", its output is named
classII_external_labels.json, and the manuscript describes the arm as agreement
with experiment for class II windows.

Composition of the 328 matching 15-mer records, computed this session:

  mhc_classes absent entirely          176
  mhc_classes ['II']                   151
  mhc_classes ['I', 'II']                1

  qualitative binding|ELISA                                    181
  IFNg release|ELISPOT                                         178
  proliferation|3H-thymidine                                   152
  qualitative binding|purified MHC/competitive/fluorescence    101
  IFNg release|ICS                                               7
  antibody help|in vivo assay                                    3
  remaining assay families                                       8

The single largest component is antibody binding measured by ELISA, which is a B
cell readout. The label vector therefore pools antibody binding, T cell
functional response and MHC class II binding, and more than half of the records
carry no MHC class at all. The scores evaluated against it are NetMHCIIpan class
II binding percentile ranks.

A negative outcome in an antibody ELISA is not evidence that a peptide fails to
bind MHC class II. Pooling that outcome with T cell and MHC binding outcomes
produces a label vector that no single predictor is expected to track, and an
area computed against it does not measure what the manuscript says it measures.

Found by an IEDB data audit that could not reproduce the reported counts of 42
and 16 on haemagglutinin and 64 and 48 on fusion protein from any class II
stratum, and verified against build_labels.py and the raw record set.

Impact: every external validity number in the manuscript is affected, at every
unit. The window-level areas, the tile-level areas and the haemagglutinin null
all rest on this label vector. The arm cannot be reported as class II external
validity until the labels are rebuilt from a single assay family with the MHC
class stated, and the recomputation must be expected to change the result rather
than confirm it.

A strict class II stratum on haemagglutinin yields approximately 2 unambiguous
positive and 11 unambiguous negative windows, which will not support the arm on
that protein at any unit. On fusion protein the MHC class II binding records
alone are a usable stratum. Those figures come from the data audit against the
UniProt reference rather than the project consensus and must be recomputed here
before use.

## D20. Epitope-search array fields treated as parallel per-assay records

Class: external record structure assumed rather than verified; silent coercion.

build_labels.py derives its positive and negative tallies by counting entries of
the qualitative_measures array, naming the results n_pos_assays and n_neg_assays
in the deposited label file, and the manuscript describes the labels as weighted
by assay outcome.

The IEDB epitope_search table returns deduplicated sets of distinct values per
structure, not parallel per-assay arrays. Verified on structure 24352, which
carries 3 entries in assay_names, 5 in qualitative_measures and 32 in
iedb_assay_ids. Across the 15-mer linear records, assay_names and
qualitative_measures have equal length in 1,014 records and unequal length in
190; iedb_assay_ids and qualitative_measures agree in 883 and differ in 321.

Two consequences. First, no outcome in epitope_search can be attributed to an
assay family or to an MHC class, so the stratification that D19 requires cannot
be performed on this table at all. Second, the deposited counts are counts of
distinct outcome categories, not of assays: a window whose structures reported
fifty positive assays and one negative receives the same tally as one reporting a
single positive and a single negative. The unambiguous classification remains
interpretable as never-reported-negative against never-reported-positive, but it
is not an assay-weighted quantity and must not be described as one.

Impact: the field names in classII_external_labels.json are wrong, the
manuscript's description of the labels is wrong, and the rebuild required by D19
must draw on the per-assay tables tcell_search, bcell_search and mhc_search
rather than on epitope_search.

## D21. Non-portable mktemp template in the verification runner

Class: environment assumed rather than verified.

run_verification.sh created the R output file with `mktemp -t rverify`. On macOS
that is accepted and produces a temporary file; on Linux the same call fails with
"mktemp: too few X's in template", because GNU coreutils requires at least three
X characters in the template. The R reimplementation step therefore aborted on
any Linux machine, including the one used to test the deposit end to end, while
succeeding on the author's Mac.

The deposit claims cross-platform execution, so a runner that only completes on
one of the two platforms is a defect in that claim rather than a nuisance.

Found by executing run_verification.sh end to end on Linux after adding the
figure step. Corrected to `mktemp "${TMPDIR:-/tmp}/rverify.XXXXXX"`, which is
accepted by both implementations.

Impact: no reported value changes. The R verification output deposited with the
manuscript was generated on macOS and is unaffected.

## D22. Attainable-maximum area carried forward from the superseded labels

Class: stale value surviving a repair.

Section 2.10 stated that, given each configuration's own tie structure, the
attainable maximum tie-aware area is 0.9749 at a resolution of 0.0336 and 1.0000
at every higher resolution. Both figures were computed against the pooled label
set of the earlier version, which carried 64 positive and 48 negative fusion
protein windows. The ceiling depends on the number of positive and negative
labels and on the tie structure across them, so rebuilding the labels by assay
family (D19) moved it, and the sentence was not recomputed.

Recomputed against the fusion protein MHC class II binding family, 27 positive
and 74 negative windows: 0.9895 at a resolution of 0.0336, 0.9997 for both the
minimum and the median percentile rank, and 1.0000 for all four ESM-2
checkpoints. The claim the sentence supports, that resolution does not bound the
area, is unaffected and if anything is stated more conservatively now.

Found by a numeric correspondence pass over the manuscript against the deposit,
which showed 0.9749 matching no deposited value. Figure 8 was drawn from the
corrected labels and was already correct; only the prose was stale.

Impact: one reported value corrected in section 2.10 and one rounding in the
Figure 8 caption. No conclusion changes.

Consequent: results/provenance_counts.json now deposits the ceiling for every
configuration, together with the sequence collection counts, the per-assay table
row counts and the epitope-table array parallelism check, so that every number
stated in the Methods traces to a deposited file.

## D23. The pooled label set did not pool outcomes for the same peptides

The abstract, the discussion and section 3.5 of version 4 stated that the pooled
label set pooled antibody binding, T cell response and MHC binding outcomes for
the same peptides, and section 3.5 argued that an area computed against a vector
mixing an antibody outcome with an MHC binding outcome estimates agreement with
neither. The argument is sound as an argument about what a pooled label means.
It is not what produced the numbers.

Measured on the deposited label files, the two constructions label almost
disjoint window sets. Of the 112 unambiguously labelled pooled windows on fusion
protein, 17 are labelled in the MHC class II binding family, 19 in the T cell
class II family, 17 in the antibody family, 22 in the union of the three, and 90
in no family at all. On the 17 windows labelled under both the pooled and the
MHC class II binding construction, not one label differs between the
constructions, and every configuration returns an identical area under either
labelling: 0.7431, 0.8125, 0.8472 and 0.7361. The 95 pooled windows that the
family restriction leaves unlabelled give 0.7676 for the minimum percentile rank
on their own.

Pooling therefore does not change the label of a window it retains. It changes
which windows carry a label, and so which regions of the protein the benchmark
interrogates. The title's proposition survives, because the estimate does depend
on the family restriction, and the stated mechanism did not.

Found by the claim and design audit of 26 December 2026, gate 1. Not detectable
by the numeric correspondence pass: every number involved was correct, and the
false statement was about what those numbers meant.

Impact: one sentence corrected in the abstract, one in the discussion, and the
closing paragraph of section 3.5 replaced by the measured overlap. No reported
value changes.

## D24. Dependence through shared provenance was never measured

Section 2.9 justified the tile unit by the fact that adjacent labelled windows
share fourteen of fifteen residues, and the tile unit removes exactly that
dependence. It does nothing about dependence through shared provenance, which
was not measured and was implicitly assumed absent.

Recorded under the label builder's own filters: of the 106 class II binding
assay rows that carry a fusion protein label, 99 come from one source reference,
leaving four references in total. The antibody family draws on ten references
with the largest supplying 99 of 123 rows, and the T cell class II family on
fifteen with the largest supplying 123 of 277. The primary external comparison
is therefore against a single study's peptide panel, with that study's design,
protocol and thresholds, and the effective number of independent observations is
smaller than any count of tiles.

Found by the claim and design audit of 26 December 2026, gate 3.

Impact: provenance counts added to sections 2.8, 3.5 and the limitations. No
reported value changes, and the interpretation of the negative result is
materially weakened, which is the honest position.

## D25. The audit script computed the complement of the area

The first form of iedb_epitopes/claim_design_audit.py counted a positive scoring
above a negative as a win. The deposit's convention, in
iedb_epitopes/external_validity_stratified.py and in R/verify_all.R alike, is
that a lower score is the stronger prediction, so a positive scoring below a
negative is the win. The script therefore returned one minus the intended area
throughout: 0.3489 where the deposit holds 0.6511, and 0.2569 where it holds
0.7431.

The error was mine and was caught before any value reached the manuscript, by
cross-checking all 21 tile medians the script recomputes against
results/external_validity_stratified.json; all 21 now agree exactly. The
orientation is stated in a comment at the function.

Impact: none on the manuscript. Recorded because the wrong values were reported
once in session, and because a complement is the failure mode a reader of this
deposit is most likely to reproduce.

## D26. Tile areas were quoted without single-tile sensitivity

Tiling the fusion protein labels leaves between five and eight positive tiles
depending on phase, against twenty five to twenty eight negative in the MHC
class II binding family, and five or six against eighteen to twenty one in the
T cell class II family. One positive tile is therefore between an eighth and a
fifth of the positive class, and version 4 quoted tile medians, in the abstract
among other places, with their spread across phases but with no indication of
how far one observation moves them.

Deleting each tile in turn: 0.6511 moves to between 0.3846 and 0.7468, 0.6400 to
between 0.4487 and 0.7857, and the T cell family's 0.7824 to between 0.6952 and
0.9238. Each range is wider than the distance between configurations.

Found by the claim and design audit of 26 December 2026, gate 10.

Impact: the ranges are stated wherever the medians are, the abstract carries the
qualifier, and section 2.9 states that the recomputation is part of the method.
No reported value changes.

Consequent for D23, D24 and D26: results/claim_design_audit.json deposits the
construction overlap, the cross-construction label agreement, the per-family
source reference counts and the leave-one-tile-out range for every
configuration, computed by iedb_epitopes/claim_design_audit.py, which
run_verification.sh now runs.

## D27. The contrast behind the title moves three things at once

The title states that external validity estimates depend on assay-family
pooling. The design contrasts the superseded label set, which required no MHC
class and restricted to no assay family and was built from the structure-level
epitope table, against the family sets, which require a recorded class, admit
one family, and are built from the per-assay tables. Three things change
together, so the contrast cannot attribute the effect to any one of them.

Separated on fusion protein, with the same unanimity rule throughout:

| construction | pos | neg | mixed | min percentile rank |
|---|---|---|---|---|
| A structure level, no class, no family | 64 | 48 | 87 | 0.7656 |
| B structure level, mhc_classes contains II | 8 | 11 | 85 | 0.7557 |
| C per assay, no class, three families pooled | 64 | 48 | 87 | 0.7656 |
| D per assay, class II required, three families pooled | 12 | 12 | 85 | 0.6910 |
| E per assay, class II required, one family | 27 | 74 | 0 | 0.6144 |

A and C are the same label set: 199 windows, the same window set, and not one
window carries a different label. The change of source table therefore accounts
for nothing. Requiring a recorded MHC class while still pooling all three
families, C to D, takes the unambiguous labels from 112 to 24 and the area from
0.7656 to 0.6910. Restricting from three pooled families to one, D to E, takes
it from 0.6910 to 0.6144 on a larger label set.

The operative choice is therefore the requirement that an MHC class be recorded
at least as much as the pooling of assay families, and the title names only the
second. A reader who pooled families while requiring the class would not
reproduce the reported detection.

A second consequence concerns D20. The array fields of epitope_search are
deduplicated sets and cannot attribute an outcome to a family or a class, which
remains true, but that defect did not affect the label set: the per-assay
rebuild reproduces the earlier labels exactly once the class requirement is
dropped. Section 2.8 presents two defects as both corrected by the rebuild,
which overstates what the second one changed.

Found by the claim and design audit of 26 December 2026 on version 4, gate 1,
re-run after the gate 1, 3 and 10 repairs of the same day. The earlier run
established that pooling changes label membership rather than label value; this
run establishes which step of the rebuild does it.

Impact: the title's attribution is not supported and the title must change.
Section 2.8 gains the decomposition and the statement that the source table
accounts for nothing. No reported value changes.

Consequent: results/label_construction_decomposition.json deposits all five
constructions with their areas and the A against C identity check, computed by
iedb_epitopes/label_construction_decomposition.py.

## D28. The abstract exceeded the journal's limit

Successive repairs added material to the abstract without anyone recounting it.
At the point the claim and design audit was re-run it stood at 534 words. The
journal's instructions for authors state that the abstract should be about 200
words maximum and that three to ten keywords are required, read from the
publisher's instructions page. A submission at 534 words would not pass the
technical check, and the overlength was a consequence of the repairs rather than
of the original draft.

Rewritten to 221 words, retaining the resolution result, the aggregation and
threshold result, the three-step decomposition of the label build, the
provenance concentration, the statement that haemagglutinin cannot be tested,
and the scope limitation verbatim. Removed from the abstract: the tile medians
quoted as point values, which gate 10 of the audit had in any case asked to be
kept out, the window overlap counts, and the leave-one-tile-out qualifier, all
of which remain in the Results. Keywords stand at eight, within the stated
range.

Found by the claim and design audit of 26 December 2026 on version 4, while
checking the abstract against the design.

Impact: no reported value changes and no claim changes. The abstract is 221
words against a stated limit of about 200, which is close enough to the stated
tolerance to submit and is noted here so that it can be trimmed further if an
editor asks.

## D29. The IEDB saturation figures were wrong, and are now recomputed

A leakage audit of 25 December 2026 reported that every nine-mer and fifteen-mer
of measles haemagglutinin and fusion protein lies inside at least one curated
linear epitope, a saturation of 1.000, with B cell assay saturation of 0.954 for
haemagglutinin and 0.976 for fusion protein. That audit ran on a fourteen antigen
subset against UniProt reference records that differ from this project's
register, in particular AAF85673.1 for haemagglutinin, and its figures were
flagged at the time as requiring recomputation before being quoted.

Recomputed against the project consensus and the project's own retrieved record,
over all curated linear epitopes that map by exact substring identity:

| protein | epitopes mapped | residues | 9-mer | 15-mer |
|---|---|---|---|---|
| H all curated | 165 | 0.8930 | 0.7882 | 0.7164 |
| H B cell subset | 94 | 0.8606 | 0.7553 | 0.6833 |
| F all curated | 218 | 0.9691 | 0.9391 | 0.9160 |
| F B cell subset | 107 | 0.9636 | 0.9336 | 0.9104 |

No value is 1.000 and haemagglutinin is far from it. The structural point stands
in weakened form: 0.9160 of fifteen-mer windows on fusion protein and 0.7164 on
haemagglutinin lie inside a curated epitope, so a selector choosing windows
without regard to any score would be scored as agreeing with the curated record
at those rates, and an overlap-based precision figure is largely determined by
the coverage of the record rather than by the procedure under test. It is not,
as the earlier figures implied, determined entirely.

This is the fifth occasion in this project on which an external record was
assumed to match its expected form and produced a wrong value. The recomputation
was prompted by the project's own standing instruction not to quote the earlier
figures.

Impact: no manuscript value changes, because these figures appear in no
manuscript. The project note that carried the 1.000 figures has been corrected,
and the final report should quote the recomputed values.

Deposited: results/iedb_saturation.json, computed by iedb_saturation.py.

## D30. The class II binding benchmark is a single-molecule panel, and the predictions were never matched to it

Predictions are aggregated across a panel of 27 class II molecules by minimum,
median or a count below a fixed rank. The labels were not measured across that
panel. Of the 106 assay rows that carry a fusion protein class II binding label,
99 were measured on HLA-DRB1*01:01, 6 on the HLA-DR1 serotype, which is the
serological equivalent of DRB1*01, and 1 on HLA-DRB1*11:01. The benchmark is
therefore 105 of 106 rows on one molecule, and the manuscript compares it
against a score aggregated over 26 molecules that were never assayed.

Both label molecules are in the prediction panel, so the matched comparison
needed no new service call. Window-level areas on fusion protein:

| score | labels on DRB1*01:01 alone, 25 pos 74 neg | plus the DR1 serotype rows, 27 pos 74 neg |
|---|---|---|
| DRB1*01:01 percentile rank, matched | 0.7238 | 0.7442 |
| minimum percentile rank, panel | 0.5886 | 0.6144 |
| median percentile rank, panel | 0.6405 | 0.6652 |
| count below rank 10, panel | 0.6322 | 0.6559 |

The matched single-molecule score exceeds every panel-aggregated score on the
same windows, by 0.13 against the minimum rule. Panel aggregation was
suppressing the agreement it was supposed to measure, which is the same class of
defect the manuscript identifies in label construction, one level down and on
the prediction side.

This does not overturn the paper's finding that the pooled detection was an
artefact of label construction, which rests on the pooled against family
contrast and is unaffected. It does change what the external arm measures. The
arm is a test of class II binding prediction for one HLA molecule on one
protein, not a test against a 27-molecule panel, and it should be reported as
such.

Found by the Cabrera-Fuentes review team on 27 December 2026, raised
independently by the virology specialist and by the simulated computational
immunology referee, and computed here.

Impact: the external arm's framing changes and a matched result is added. No
previously reported value is wrong; the panel-aggregated areas remain correct
for what they measure.

Deposited: results/allele_matched_external.json, computed by
iedb_epitopes/allele_matched_external.py.

## D31. The class I panel contains no HLA-C, and the class II panel is molecules not alleles

Section 2.2 stated that class I predictions were made over 27 HLA-A, HLA-B and
HLA-C alleles. Read back from the cached prediction responses themselves, the
width-9 panel is 16 HLA-A and 11 HLA-B alleles and contains no HLA-C at all. The
width-15 panel is 11 HLA-DRB1, HLA-DRB3*01:01, HLA-DRB3*02:02, HLA-DRB4*01:01,
HLA-DRB5*01:01, six HLA-DQ heterodimers and six HLA-DP heterodimers, so twelve
of the 27 are alpha and beta pairs and "alleles" is the wrong noun for them.

This matters beyond wording. A coverage claim for any population rests on which
loci are represented, and HLA-C is absent from the class I reference set that
this work and much of the field use by default.

Found by the review team of 27 December 2026 and verified here against the
deposited cache rather than against the panel file, so the check is on what was
actually requested.

Impact: one Methods sentence corrected. No computed value changes, because the
panel used is the panel described by the cache.

## D32. The labelled set is an offset-five peptide walk, and a better analysis unit follows from that

Section 2.9 motivates the tile unit with the sentence that adjacent labelled
windows at stride one share fourteen of fifteen residues. The labelled set is
not at stride one. Consecutive labelled windows of the fusion protein class II
binding family are five apart in 90 of 100 consecutive pairs, with two gaps of
20 and the remainder at 2, 3, 4 or 6, and no gap of 1 anywhere. Adjacent
labelled windows therefore share ten residues, not fourteen. The companion
statement that 98 of 100 consecutive labelled pairs overlap is correct.

The geometry is a property of the source peptide library, which is one
laboratory's offset-five scan, and it supplies a mechanical statement of the
provenance limitation that is sharper than the statistical one: the benchmark is
one library, with that library's offset, length and coverage.

It also yields a better analysis unit than either option previously considered.
Keeping labelled windows at least fifteen starts apart gives genuine residue
disjointness by construction. Measured on fusion protein:

| unit | observations | positives | negatives | phases | residue disjoint |
|---|---|---|---|---|---|
| tiles, stride 15 (current) | 34 tiles | 5 to 8 | 25 to 28 | 15 | no, 14 shared |
| tiles, stride 29 | 17 tiles | 2 to 6 | 10 to 16 | 29 | yes |
| lattice thinning | 33 to 34 | 9 to 11 | 22 to 25 | 3 | yes |

Thinning dominates both: it is genuinely disjoint, retains more positives than
either tiling, needs three phases rather than fifteen, and requires no majority
vote with ties dropped, which removes the prevalence shift that rule introduces.
The thinning lattice depends on the peptide panel and not on the outcome, so it
does not repeat the defect for which the maximal-run definition was rejected.
On the T cell class II family it gives 25 to 26 observations with 5 positives at
every phase.

Found by the review team of 27 December 2026. The label-spacing measurement came
from the virology pass and the unit comparison was computed here.

Impact: the analysis unit should change, which moves every tile quantity in the
manuscript. No previously reported value is wrong for the unit it describes.

## D33. The external permutation was one-sided and is now two-sided

The permutation test accepted a permuted area only when it equalled or exceeded
the observed one, at `if auc(d2, Pp, Np) >= a - 1e-12`, so the test was
one-sided in the upper tail. The manuscript never said so.

The score orientation is a stated convention, fixed before any area was
computed but a convention nonetheless, and section 2.4 already reports two
fusion protein areas close to 0.5 without a directional claim for that reason.
A one-sided upper-tail test cannot separate a score that carries no information
from one that carries information with the opposite sign, so areas of 0.3259 and
0.3786 were described as sitting near chance when under a prespecified direction
they are evidence against that direction.

The rebuilt arm uses a two-sided test on the distance of the area from 0.5.

Found by the review team of 27 December 2026 and verified at the code line.

Impact: the external p values change. No area changes, and no conclusion
changes, because nothing reached significance under either form.

## D34. Two ways of selecting the prediction table silently returned the wrong one

Recorded because the deposit should carry the traps as well as the results, and
because both were hit while rebuilding the external arm.

Selecting the cached class II table as the one with the largest maximum window
start returns haemagglutinin, which has 603 windows against the fusion
protein's 536, and scores one protein against the other protein's labels. Done
once in a container working copy, it produced an apparent collapse of every
area to chance, which would have reversed the manuscript's central external
result had it been believed. It was caught by checking the window-unit areas
against results/external_validity_stratified.json, where all nine mismatched.

Selecting instead every table whose starts end at 536 returns seventeen tables,
because the ten drawn fusion protein haplotypes are also 550 residues long.

The consensus table is identified by its sequence digest, which is what the
deposit's other scripts use. iedb_epitopes/external_thinned.py now selects that
way, asserts the digest is present, asserts the window count, and asserts that
its window-unit areas reproduce the deposited file exactly before computing
anything at the new unit.

Impact: none on any reported value. The self-check is now part of the script.
