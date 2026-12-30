# Defect register, manuscript two measles pilot

Opened 26 December 2026. Every entry is recorded whether or not a reported value
changed, and classes found clean are recorded alongside defects found.

Entries that name an internal co-author review refer to review of the draft by a
co-author of this manuscript before it was submitted anywhere. They are not journal peer review, and no entry in this file
records the comments of a journal referee.

The manuscript version submitted to IJMS states that this register held 112 entries when
that version was submitted, which was its state on 30 December 2026. Entries added after
that date are recorded here rather than withheld, so the manuscript's figure is a snapshot
of the submitted version and not a running count. The earlier arrangement, under which the
manuscript carried 109 and the later entries were left for the first revision, is recorded
in D110 and D111 and was superseded when the submitted version was corrected before
submission.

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

## D35. The percentile threshold axis is definitional at both units

Windows are selected strictly below a cut on one monotone aggregated score, so
four increasing cuts give four nested sets. For nested A inside B the Jaccard
index is exactly the ratio of their sizes, and the tabulated axis value is the
median of the six pairwise ratios. The axis therefore carries no information
beyond selection size, which section 3.2 already reports separately.

Verified by recomputation at both units. Class II haemagglutinin selects 116,
189, 447 and 533 windows at cuts of 1, 2, 10 and 20, whose median pairwise ratio
is 0.3887 against the reported 0.3887; those selections cover 397, 526, 613 and
616 residues, whose median pairwise ratio is 0.8043 against the reported 0.8043.
Class II fusion protein selects 106, 157, 357 and 439 windows, median ratio
0.3987 against the reported 0.3987, covering 386, 430, 518 and 550 residues,
median ratio 0.8060 against the reported 0.8060. All four match exactly.

The nesting argument holds identically for class I, whose tabulated values are
0.5217 and 0.4897 at window level; the class I cache is keyed differently and
the direct recomputation was not run.

The reported reversal between units is therefore the difference between a window
count ratio and a residue coverage ratio, where coverage saturates at 616 of 617
and 550 of 550 residues. It is not a finding about which regions a pipeline
returns. The cut changes content in one direction only, by admitting more
windows.

Found by the review team of 27 December 2026 and reproduced here.

Impact: the threshold axis is removed from the cross-axis comparison in Table 2
and Figure 2 and reported as a size axis. The reversal claim is withdrawn from
the abstract, section 3.2, the discussion and the conclusions. One of the four
axes is lost, which is the correct outcome: it was never an axis.

## D36. An interpretation that the choice of analysis unit reverses

Found by: inspection of the regenerated Figure 5, which prompted depositing the
window-unit area for the matched configuration in every family.

Section 3.5 reported that in the T cell class II family the matched single-molecule
rank falls near the bottom of the eight configurations, and explained this by noting
that those labels were not measured on HLA-DRB1*01:01. The explanation was attached
to a value that the choice of unit reverses. At the residue-class unit the matched
rank is sixth of eight at 0.4318; at the window unit it is first of eight at 0.6761.
That family has two evaluable classes carrying five and three positive observations.

Changed a reported description, and added a reported value. The text now states the
disagreement between the units, contrasts it with the MHC class II binding family,
where three classes and 27 positive windows give almost the same ordering at both
units, and offers no interpretation of the ordering. No previously reported number
was wrong.

Deposited: results/external_thinned.json now carries area_window for every
configuration in every family. The 21 values that external_validity_stratified.json
also holds reproduce it exactly.

## D37. Sentences and a table left stale by the residue-class rebuild

Found by: correspondence audit of the rebuilt manuscript against the deposited code
and result files, run after the rebuild rather than before it.

Four defects, none of which changed a computed value.

The Introduction still said the grid varies four axes. The percentile cut had been
withdrawn as an axis under D35, and the Abstract and the Limitations had both been
updated to three. Corrected to three.

Table 1 was titled "Resolution for every scoring configuration" and did not contain
the matched single-molecule configuration, which by then appeared in Figures 5, 6 and
8 and in the external table. The caption therefore claimed more than the table held.
The row was added at 0.2444.

Table 1 was never cited anywhere in the body. A citation was added in section 3.1,
where resolution is reported.

The table of record and haplotype draws in section 3.3 carried no number, no caption
and no citation. It is now Table 3, with a caption, cited from section 3.3. The
external agreement table became Table 4, and the two references to it, one in the body
and one in the caption of Figure 5, were repointed.

A units error of my own was caught before it reached the manuscript. The resolution
first deposited for the matched configuration was computed over the 101 labelled
windows, while Table 1's other values are computed over every scored window. Tabulating
0.6436 beside 0.3619 would have compared two different denominators. The deposited
quantity is now over every scored window, and the three values Table 1 already carried
reproduce from it exactly at 0.3619, 0.1847 and 0.0336.

Deposited: results/external_thinned.json now carries resolution for every configuration.

## D38. An undisclosed p value combination rule, replaced rather than disclosed

Found by: the v5 review team, statistician pass, reading the deposited code against
Methods 2.9.

external_thinned.py passed the median of the per class permutation p values to Holm.
That quantity is not a p value, it is severely conservative on three classes, and the
Methods never stated it. The manuscript's own thesis is that undisclosed analytic
choices change what a benchmark appears to show, and this undisclosed choice was the
one most favourable to the manuscript's headline of non detection.

It is replaced, not merely disclosed. Family significance is now a stratified label
permutation: labels are permuted within every evaluable residue class simultaneously in
each of 10,000 draws, the median area across classes is recomputed, and the observed
median is compared with its own permutation distribution. One set of draws is shared by
every configuration in a family so that Holm is applied to comparable tests. No
combination rule is needed and no independence between classes is assumed, which matters
because 99 of the 106 assay rows that carry a label come from one reference.

The fast path uses midranks and was verified two ways: the recomputed median statistic
reproduces the deposited area_median for all 24 rows, and the headline p was recomputed
with the original pairwise routine, giving 0.0094 against the deposited 0.0094.

Changed reported values. On the MHC class II binding family the smallest Holm adjusted
value moves from 1.0000 to 0.0752, for the matched configuration, whose uncorrected
stratified p is 0.0094. The substantive conclusion is unchanged: nothing reaches 0.05
after correction in any family. A second defect was found while fixing this: area_median
was the median of class areas already rounded to four places, which moved the last digit
on one configuration. Medians are now taken at full precision.

## D39. Two controls the central claim needed, neither previously run

Found by: the v5 review team, biomedical and statistician passes.

Control 1. The reported detection was a window unit result and the reported non
detection a class unit result, so the contrast carrying the paper's central claim
crossed two units. The pooled construction is now analysed at the residue class unit
under the same stratified test. Six of eight configurations survive Holm, the smallest
being 0.0024, against a smallest of 0.0752 for the per family labels at the same unit
and the same test. The claim that label construction changes the verdict is therefore
demonstrated at one unit rather than across two. The pooled set is better balanced, 64
positive against 48 negative where the family set is 27 against 74, so part of the gap
is power and the text says so.

Control 2. The matched comparison set one molecule against statistics taken over a panel
of 27 without scoring the other 26 alone, so the design could not separate a molecule
that matches the assay from any single molecule beating an extreme value statistic over
27. Every panel molecule is now scored alone. HLA-DRB1*01:01, the molecule the labels
were measured on, ranks 1 of 27 at the window unit but 6 of 27 at the class unit, and
four molecules it was never measured on have lower stratified p values: DRB5*01:01 at
0.0046, DRB1*04:01 at 0.0047, DRB1*15:01 at 0.0072 and DRB1*04:05 at 0.0088, against
0.0094 for the assayed molecule. DR molecules have a higher median area than DQ, 0.6582
against 0.4988, with DP intermediate at 0.5825, but the distributions overlap and no
clean separation by locus exists.

Changes a reported claim. The matched molecule result is not supported at the unit used
for inference. What the data support is that single molecules generally outperform panel
aggregates and that the assayed molecule is among the better ones without being
distinguishable from several it was never measured on.

Deposited: results/central_claim_controls.json, from iedb_epitopes/central_claim_controls.py.

## D40. Whether the test is valid, which no reimplementation can establish

Found by: the author, asking what would strengthen the two implementation claim of
section 2.11.

Section 2.11 states correctly that the Python and R implementations are independent in
code path and language only, and that agreement between them verifies transcription and
arithmetic rather than design. Two analyses were added that test the inference instead,
neither of which a third implementation would have provided.

The tie floor. Scores in this grid differ in resolution by more than an order of
magnitude, from 0.0336 to 1.0000. A heavily tied score gives a lumpy permutation
distribution, and a two-sided test on such a distribution can be conservative enough that
no arrangement of the labels would reject, which would make the reported non detection
uninformative. Computed for every configuration: the smallest attainable Holm adjusted
value is 0.0008 for seven configurations and 0.0012 for the count of alleles below rank
10, the most degenerate score in the grid. Every configuration can therefore reach
significance, and the non detections are informative rather than artefacts of the test.

The detectable effect. Section 5 asserted that a design of this size can detect a large
discrimination effect and not a weak one without saying where the boundary lies. At the
observed class sizes, with untied scores, the area detectable at 80 percent power is
0.726 uncorrected and 0.783 after Holm for the MHC class II binding family, 0.824 and
0.886 for the T cell class II family, and 0.717 and 0.770 for the antibody family. The
largest observed median in the binding family is 0.7148 for the matched configuration,
which lies below the 0.783 the design would need. The non detection is therefore
quantified rather than asserted.

Changed a reported claim: section 5 now states the boundary instead of asserting that one
exists. No previously reported value changed.

Deposited: results/design_sensitivity.json from iedb_epitopes/design_sensitivity.py. The
runner was also corrected, since it did not invoke central_claim_controls.py and so did
not reproduce two quantities the manuscript reports. That was audit finding A2.

## D41. Reported p values were Monte Carlo noise in their last two digits

Found by: an independent reimplementation written from the Methods text alone, with every
existing implementation of this analysis withheld from it.

That reimplementation reproduced every deterministic quantity exactly: three evaluable
residue classes on the MHC class II binding family, class areas 0.7510, 0.6154 and 0.7148,
and a median of 0.7148. It returned 0.0082 for the matched configuration where this
analysis reported 0.0094, and attributed the difference to the random generator rather
than to the code.

Checked and confirmed. At 10,000 draws the matched configuration returns 0.0093 under
random.Random, 0.0087 under numpy default_rng and 0.0106 under numpy RandomState, all at
seed 42, and 0.0086 to 0.0112 across four further seeds. The Monte Carlo 95 percent
interval on 0.0094 at that draw count is 0.0075 to 0.0113, so the fourth decimal and part
of the third carried no information. Four decimal places on such a value is false
precision, and this project's own standard is that a result which moves with the seed is
not a result. The two implementation agreement of section 2.11 could not detect this,
because Python and R were both run at the same draw count and both inherited the same
error.

Repaired by raising the draw count to 1,000,000 in external_thinned.py and
central_claim_controls.py, and by depositing the 95 percent Monte Carlo half width beside
every p value so that the reported precision can be checked rather than assumed. At that
count two independent generators agree to within 0.0002 on every configuration. Making
this affordable required two changes that are also more faithful to the stated design:
class midranks are computed once rather than per draw, which is exact and was verified
against the pairwise form, and the draws are generated once per family and scored against
every configuration in a single pass, which is what sharing the draws means.

Changed reported values. Every area is unchanged, as it must be, since areas are
deterministic. Every p value moved in the third or fourth digit, and every ordering and
every Holm verdict was preserved except one: ESM-2 650M and the count of alleles below
rank 10 exchange positions, and at the new draw count they differ by 0.0008 with a half
width of 0.0006 each, so they are reported as not separable rather than ordered. The
matched configuration moves from 0.0094 to 0.0100 and its adjusted value from 0.0752 to
0.0799; the pooled control's smallest adjusted value moves from 0.0024 to 0.0011 and its
attribution from the largest checkpoint to the matched rank, because several
configurations had been pinned at the old floor of one draw in ten thousand and their
ordering there was arbitrary. Nothing crosses 0.05 that did not before.

Deposited: results/external_thinned.json and results/central_claim_controls.json, both at
1,000,000 draws with half widths.

## D42. The multiplicity family is itself a specification choice

Found by: the same reimplementation, which observed that the Methods never define what
makes a family.

Correcting across the eight configurations as one family gives the matched configuration
an adjusted value of 0.0799. Correcting within two families of four, separating the
language model checkpoints from the rules derived from binding predictions, gives 0.0400.
The verdict at the conventional threshold turns on a grouping that no prespecification
fixed in print, which is the effect this manuscript documents elsewhere, now appearing in
its own analysis.

The family of eight is retained because it is the grouping used throughout, and because
selecting the grouping after seeing which one yields significance is precisely the
behaviour under study. The sensitivity is now computed inside external_thinned.py and
deposited as holm_under_two_families_of_four, so it is a value read from a file rather
than an assertion, and it is stated in the limitations.

Changed a reported claim, not a reported value.

## D43. Locus medians were window-unit values in a class-unit passage

Found by: recomputation of the single-molecule control while repairing D41.

Section 3.6 moves to the residue-class unit, then gives locus medians of 0.6582 for DR,
0.4988 for DQ and 0.5825 for DP with no unit named. Those are window-unit values. At the
residue-class unit the same comparison gives 0.6478, 0.5040 and 0.5819. A reader would
have taken the first set as class-unit values, because the preceding sentence is at that
unit. This is the same defect class as the resolution denominator caught in D37.

Repaired by naming the unit and reporting both sets, with the class-unit ranges. The
conclusion is unchanged: the three distributions overlap at either unit and no separation
by locus holds.

Changed a reported description. The values themselves were correct for the unit they were
computed at.

## D44. The single-molecule control listed four molecules where its own rank implied five

Found by: recomputation while repairing D41.

Section 3.6 stated that the assayed molecule ranks sixth of 27 at the residue-class unit
and then listed four molecules with smaller stratified p values. Sixth of 27 means five
molecules stand ahead of it. The omitted molecule is the DPA1*03:01/DPB1*04:02
heterodimer at 0.0088, and its omission mattered beyond arithmetic, because it is the only
non-DR molecule among the five and therefore bears directly on the claim in the next
sentence that no separation by locus holds.

Repaired by listing all five. Changed a reported value, since the count was wrong.

## D45. The manifest was built by hand and had drifted from the deposit

Found by: the integrated audit, findings A1 and A2.

MANIFEST.sha256 listed 1,952 files where the deposit held 2,030 tracked ones. Two files
were absent from it, four digests no longer matched, and seven entries named figures that
had been renamed and no longer existed, so run_verification.sh reported CHANGED on every
run and the report was ignored because it was always wrong. A manifest that always fails
verifies nothing. Separately, the runner never invoked central_claim_controls.py, so two
quantities the manuscript reports were not reproduced by the verification script.

Repaired by make_manifest.py, which takes the deposit from git rather than from a
directory walk, so ignored caches and stray files cannot enter it and renames cannot leave
stale entries, and which reports what was added, removed or changed on every run. The
runner now invokes central_claim_controls.py and design_sensitivity.py. The manifest check
passes on 2,034 files with none changed and none missing, and results/external_thinned.json
reproduces byte for byte at 1,000,000 draws, which is what makes the manifest worth
checking.

Seven tracked figure files remain pending a staged deletion; they are renames that have
not been committed, and make_manifest.py names them on every run until they are.

Changed no reported value.

## D46. The detection gap was attributed to label construction without separating it from size

Found by: the mandatory claim and design audit, gate 1, run on the retitled version.

The manuscript contrasts two label constructions at one unit under one test. The pooled
construction leaves six of eight configurations surviving correction and the single family
construction leaves none, and section 3.5 attributes the change to which assay rows are
allowed to supply a label. That section already concedes that the pooled set is larger in
positives and differently balanced, 64 against 48 where the family set is 27 against 74,
and that part of the gap is therefore power. The concession was a sentence, not a
measurement, and the title and conclusions did not carry it.

The two explanations were separated by holding the construction fixed and removing the
size advantage. Positives were drawn at random from the pooled set down to 27, the count
the family set carries, with all 48 pooled negatives kept, and the whole pipeline rerun:
the same eight configurations, the same residue class unit, the same evaluability rule,
the same stratified permutation and the same Holm family. The subsample matches the family
set on evaluable class count, median three, and is at a power disadvantage to it, forming
1,296 discordant pairs against 1,998.

Across 500 subsamples, at least one configuration survives correction in 349, which is
69.8 per cent, with a median of one survivor and a median smallest adjusted value of
0.0232. Equalising the positive count therefore does not erase the pooled construction's
detection, and the gap is not an artefact of how many positives each construction carries.

The same run bounds the claim in the other direction. Zero survivors occurs in 151 of the
500 size-matched subsamples, 30.2 per cent. The family set's zero therefore lies near the
thirtieth percentile of what the pooled construction itself returns at matched size, so a
single observation of non detection is not by itself evidence that construction rather
than sampling produced it. The design demonstrates that a change of construction can
reverse the verdict, and does not establish that construction decides it.

Changed a reported claim. No reported value changed. The title verb and the corresponding
sentences in the abstract and conclusions overstate what this design separates, and are
listed for repair in the audit register rather than altered during the audit.

Each configuration's p value in this control carries Monte Carlo error at 20,000 draws, so
individual replicates near the corrected threshold can flip; the reported fraction is an
aggregate over 500 replicates and is not sensitive to that.

Deposited: results/construction_vs_power.json from iedb_epitopes/construction_vs_power.py.

## D47. The T cell class II family is majority murine and is scored against a human HLA panel

Found by: the gap-rule virology and computational immunology pass of the review team,
from the source references; confirmed here at row level from this deposit's own cached
IEDB responses.

The retrieval constraint binds the antigen's source organism and nothing else. No filter
restricts the assay host or the MHC to human, and the words host, species, mouse, murine
and H-2 appear nowhere in the Methods or Results. Every labelled window is then scored by
percentile ranks aggregated over a 27 molecule human HLA panel, and by HLA-DRB1*01:01 in
particular.

Joining the rows that supply fusion protein labels to host_organism_name through
pubmed_id, in iedb_epitopes/assays_tcell.json, assays_bcell.json and assays_mhc.json:

| family | rows supplying F labels | non-human share |
|---|---|---|
| MHC class II binding | 106 | 0.0 per cent |
| antibody binding | 123 | 17.3 per cent |
| T cell class II | 277 | 57.4 per cent |

The T cell class II family's largest contributor, reference 7870057, supplies 123 of 277
rows and is a BALB/c H-2d mouse immunisation over 108 overlapping pentadecapeptides of the
fusion protein. Reference 1710646 adds 7 rows in CBA mice and 2212993 adds 12 rows that
are 92 per cent murine. The same assay file carries 274 rows whose MHC restriction string
is H2-d class II and 62 whose string is H2-k class II. A murine H-2 restricted T cell
outcome is not predictable by a human HLA class II method, so for the majority of that
family the predictor and the label describe different restriction systems.

The headline family is unaffected. All 106 rows supplying the MHC class II binding labels
are human, so the central claim and every number in section 3.5's binding paragraph stand
as reported. The antibody family is 17.3 per cent non-human, which matters less because
antibody epitopes carry no MHC restriction, but the host is still not what the manuscript
implies.

Changes a reported result. The T cell class II block of Table 4, the T cell paragraph of
section 3.5 and the training-overlap speculation in section 5 rest on a family that is
majority murine. The arm needs a host constraint and a rerun, or it needs to be reported
as what it is. A simpler explanation for the T cell ordering than the one section 5 offers
is now available.

Deposited: the join is reproducible from iedb_epitopes/assays_*.json and
results/claim_design_audit.json. The per-row host field was present in the cache
throughout and was never read.

## D48. Repair of D47, and what restricting the assay host changed

The host constraint of D47 was applied at the point where labels are formed, in
build_labels_stratified.py, and to the provenance audit so that the two agree. Rows are
kept only where host_organism_name begins Homo sapiens.

What it removes: 508 of 807 T cell class II rows, 841 of 1,256 antibody rows, and none of
the 119 MHC class II binding rows.

The MHC class II binding family is unchanged in every respect. It carries the same 101
labeled windows, 27 positive and 74 negative, the same three evaluable classes at (13,19),
(7,26) and (5,27), and every area, p value and adjusted value in it reproduces to the last
digit, including the matched configuration at 0.7148 with p 0.0100 and Holm 0.0799. The
central claim of the paper rests on that family and is untouched.

The constraint does more than remove rows, and this was not anticipated. Non-human rows
return a negative outcome in 43.5 per cent of the antibody table against 18.6 per cent for
human rows, and 61.5 per cent against 44 per cent in the T cell table. They therefore
disagreed with human rows on the same window and forced it into the excluded mixed
category. Removing them resolves those windows:

| set | before | after |
|---|---|---|
| fusion protein, T cell class II | 13 pos, 38 neg, 51 windows | 55 pos, 45 neg, 100 windows |
| fusion protein, antibody | 78 pos, 25 neg | 76 pos, 25 neg |
| hemagglutinin, antibody | 1 pos, 29 neg, 49 mixed | 48 pos, 31 neg, 0 mixed |

Two reported results change as a consequence. The T cell class II family moves from two
evaluable classes with as few as three positive observations to three classes at (18,13),
(19,14) and (14,17), and its detectable area at 80 per cent power improves from 0.886 to
0.740 after correction. It still detects nothing, which the larger and balanced set makes
a more informative non detection than the earlier one.

Hemagglutinin becomes testable in the antibody family, 48 positive against 31 negative
across three evaluable classes, and is reported in Table 4. Every one of those classes
holds exactly three positive observations, the evaluability minimum, so the arm is thin
and is reported with its range. The statements that hemagglutinin carries at most two
positive labels in any family and that the external arm rests on fusion protein alone were
true of the unfiltered label set and are false of this one. Both have been removed.

Provenance concentration rises, because the references the constraint removes are the
non-human ones. The T cell family now draws on five references with the largest supplying
107 of 118 rows, and the antibody family on three with the largest supplying 99 of 101.
That is reported in section 3.5.

external_thinned.py was parameterised by protein so the hemagglutinin arm uses the same
code path, the same unit, the same test and the same correction as the fusion protein
arms, and its window-unit self-check was made protein-aware, which caught the first
attempt comparing hemagglutinin areas against fusion protein's deposited values.
design_sensitivity.py now reads evaluable class sizes from the deposit rather than from
written-in constants, which had become wrong the moment the class sizes changed.

Deposited: results/external_thinned_H.json, and the host_constraint block of
results/external_labels_stratified.json recording what was removed and from which hosts.

## D49. An import silently overwrote a results file with degenerate values

Found by: a numeric traceability sweep over the manuscript after the D48 repairs, which
reported four control p values as untraceable. They were untraceable because the file no
longer held them.

construction_vs_power.py imports central_claim_controls.py to reuse strat_test_many, and
forces the draw count to one for the duration of the import so that the import does not
pay for a million-draw analysis it never uses. Importing a script executes it, including
its final write, so the import replaced results/central_claim_controls.json with a run at
one draw. Every p value in it became 0.5 and every adjusted value 1.0. The file carried
those values while the manuscript continued to cite the correct ones, and nothing failed:
the runner reported no error, because no error occurred.

This is the defect class the register calls silent coercion, arriving through module
import rather than through arithmetic. It was introduced by the D46 work on the same day.

Repaired on both sides. central_claim_controls.py now exits before its write when
CCC_IMPORT_ONLY is set, and construction_vs_power.py sets that flag for the duration of
the import and catches the resulting SystemExit, which otherwise terminated the caller
without output. The file was regenerated and reproduces the hash it held before the
overwrite, 8ab401f54451a2b0.

Changed no reported value, because the manuscript was never updated from the corrupted
file. Had the sweep run a day later, it would have been.

## D50. The window-unit multiplicity family ran at the draw floor and its size was never stated

Found by: the review team's numeric pass, confirmed here.

Section 3.5 reported four adjusted values of 0.0007, 0.0007, 0.0010 and 0.0028 for the
pooled window-unit comparison. Those came from holm_external_validity.json at 10,000
draws, where the two smallest raw p values were one and two draws in ten thousand, which
is the floor the count permits. A value at the floor is a statement that the test could
not resolve it, not a measurement, and it was quoted to four decimals in a manuscript that
states three sentences earlier that the fourth decimal at that count is noise. D41 raised
the count for two other result files and left this one.

The family size was also undisclosed. This correction runs over seven configurations,
because the matched single-molecule configuration is not in the window-unit set, while
every other correction in the paper runs over eight. Section 5 identifies the family
definition as a specification choice that moves the verdict, so leaving one family size
unstated was the defect that section warns about.

Repaired by raising the count to 200,000, which puts the floor at five in a million rather
than one in ten thousand, and by stating both the family size and the count in the text.
The four values become below 0.0001, below 0.0001, 0.0001 and 0.0019. The verdict is
unchanged: the same four survive and the same three do not. The count differs from the
1,000,000 used for the stratified test because this is a separate analysis and a million
draws here costs twelve minutes for no gain in the reported digits.

Also repaired in the same pass: the span of class medians, the median range width and the
maximum range width that section 3.5 and Figure 6 report were computed in prose from
deposited rows but were not themselves deposited. external_thinned.py now deposits them
per family as class_spread, so a reader can check them against a file.

## D51. A failed R run was committed over a successful one, and the runner caused it

Found by: running the deposit end to end on a machine without R, while repairing the
review findings.

run_verification.sh ran Rscript, copied whatever it produced into
R/r_verification_output.txt, and only then checked the exit status. On a machine with no
R, the copy therefore replaced the deposited verification with the single line
"Rscript: not found", and that replacement was committed. The deposit has carried a
failure message in place of its R evidence since commit d6ffdf8; the real 33 line output
is in dade477. Section 2.11 claims two independent implementations, and for a reader
checking that claim the file supporting half of it was an error message.

Two repairs. The real output was restored from the earlier commit and verified rather than
assumed: compare_r_output.py reports 76 deterministic quantities compared with 0
disagreements, and 28 bootstrap bounds with a maximum deviation of 0.0104 against a seed
envelope of 0.0193. The restored output remains valid because every quantity R checks
comes from the consensus, the sampled sequences and the ESM scores, none of which the
host constraint of D48 touched.

The runner now treats the deposited output as evidence. It checks for Rscript first, says
so and leaves the file alone when R is absent, and replaces the file only after a run that
exits zero. A machine without R therefore verifies python against the deposited R output
instead of destroying it.

Changed no reported value.

## D52 Manuscript text narrated its own correction history

Eleven passages of the manuscript described what an earlier draft had done before
stating what this analysis does: the estimator misnamed in section 2.4, the label route
of section 2.8, two rejected unit definitions and a retired combining rule in section
2.9, the percentile axis in section 3.2, the withdrawn overlap analysis in section 3.7,
the resolved mixed windows in section 5, a superseded draw count in section 3.5, and a
claim narrowed in section 3.6. A reader of the published article cannot check a draft
they have never seen, and a methods section that argues with its own history reads as
provisional.

The passages were rewritten to state the method and its justification directly. Nothing
substantive was dropped: the reason consecutive window starts are not the unit, the
reason label runs are not the unit, the reason no combining rule is applied, the reason
the percentile cut is not an axis, and the reason no class II overlap statistic exists
all remain, now as statements about this design rather than about a former one. Two
passages were reclassified rather than removed, because they were never draft history:
the mixed windows that the host constraint resolves are a property of the pipeline, and
the 10,000 draw floor is a property of Monte Carlo resolution. Both are now in the
present tense.

This register and the cover letter carry the correction history. The register is
deposited and public, so the record is not lost by removing it from the article.

Changed no reported value.

## D53 Two manuscript figures lagged the labels they were drawn from

make_figures.py writes into the deposit at figures/. The manuscript references
../figures_v4/ in the parent folder, and nothing copied between the two. The host
constraint of D48 changed the label counts, make_figures.py was rerun and wrote correct
figures into figures/, and the copies the manuscript actually compiles were left at their
pre-constraint state.

Two of the eight had drifted. Figure 4 panel c and Figure 5 carry label counts in their
panel headers, so both showed the unconstrained numbers: Figure 5 read 13 positive and 38
negative for the fusion protein T cell family against 55 and 45 in the text, and 78
against 76 positive in the antibody family. The remaining six are byte-identical between
the two folders, because they are drawn from scores and the consensus rather than from
labels, and the host constraint touched neither.

This was found by rendering the built Word file and reading the figure page against the
text, not by any check that compares numbers, because no check compares a number in the
manuscript with a number drawn inside an image.

Two repairs. The current figures were copied into figures_v4 and verified by checksum
against the deposit, and the submission TIFFs were regenerated at 1200 dpi from the same
drawing code. run_verification.sh now copies figures/ into ../figures_v4/ after
make_figures.py and names every file it refreshes, so a stale copy is reported rather
than compiled.

Changed no reported value. Two figures now agree with the text that describes them.

## D54 Section 5 reported provenance concentration with pre-constraint row counts

Section 5 stated that one reference supplies 99 of 123 rows in the antibody family and
123 of 277 in the T cell class II family. Those are row counts from before the host
constraint of D48. The deposit records 99 of 101 antibody rows and 107 of 118 T cell
rows after it, and section 3.5 carried those correct figures, so the manuscript
contradicted itself between two sections.

The error was not only numerical. The sentence ranked the families, calling the antibody
family a weaker case of provenance concentration and the T cell family the weakest. After
the constraint the antibody family is the most concentrated of the three, at a share of
0.980 against 0.934 for the binding family and 0.907 for the T cell family. The sentence
therefore reassured the reader in the wrong direction about the family that most needed
the caveat.

Found by comparing two sentences that report the same quantity, which is the
one-quantity-two-descriptions check. The host constraint changed every row count in the
paper, and this sentence sat in a section that was reviewed for its argument rather than
recomputed.

Repair. Section 5 now states 99 of the 101 antibody rows and 107 of the 118 T cell class
II rows, and no longer ranks the families, because all three are concentrated to a
similar degree.

Changed two reported values, both in section 5.

## D55 The runner overwrote a cited result with a lower-powered run

The Conclusions and section 3.5 report that detection survives in 69.8 percent of 500
size-matched subsamples and that zero survivors occur in 30.2 percent. Those values come
from a run of construction_vs_power.py at 500 replicates. The script's own default is
200, run_verification.sh invoked it without setting the replicate count, and the
verification run therefore replaced the deposited result with a 200 replicate run giving
68.5 percent and 31.5 percent.

The manuscript was correct and the deposit was not, which is the reverse of the usual
direction and is why a check that compares prose against the deposit would have reported
the prose as wrong. Re-running at 500 replicates reproduces 349 of 500, which is 69.8
percent, and 151 of 500, which is 30.2 percent, so both cited values are confirmed.

This is the same class as D51: the runner replaced deposited evidence with the output of
a weaker configuration rather than reproducing the configuration that was cited. A
verification script that silently lowers a parameter does not verify the result, it
replaces it.

Repair. run_verification.sh now sets REPS=500 explicitly, with a comment saying that this
is the replicate count the manuscript cites and that the script default is lower.

Changed no reported value. The deposit now matches the manuscript.

## D56 Correct numbers that no deposited file established

An exhaustive sweep extracted 879 quantitative claims from the manuscript and tried to
match each against the deposit. Bare numeric matching cleared 839 of them, but that test
is nearly worthless: a value matches any field that happens to hold it, and several
"matches" resolved to unrelated fields such as a timing in seconds. Checking the
remainder by meaning rather than by value left four groups of numbers that no deposited
file established.

Section 3.2 states that the class II hemagglutinin selections at cuts of 1, 2, 10 and 20
cover 397, 526, 613 and 616 residues, and the fusion protein selections 386, 430, 518 and
550. region_level.py computed those sets and used them for the median ratios it deposits,
but discarded the per-cut counts.

Section 2.8 states that non-human rows return a negative outcome in 43.5 percent of the
antibody table against 18.6 percent for human rows. That contrast is the mechanism behind
D48, and nothing deposited it.

Section 3.5 compares DR, DQ and DP molecules at both units with six medians. They were
derived from the single-molecule control rows and never written down.

Section 2.9 justified the draw count by a range of 0.0086 to 0.0112 observed at 10,000
draws across generators and seeds. That was a development observation. The seed was
hardcoded, so it could not be reproduced from the deposit at all.

Every one of these numbers proved correct on recomputation, which is the point worth
recording: the defect was traceability, not accuracy, and a reader could not have told
the difference. The first three now have deposits, and all values reproduce exactly:
residue coverage from region_level.py, the outcome split by host class from
build_labels_stratified.py, and per-locus medians from a new locus_summary.py. Adding
the host deposit left the label sets byte-identical, checked by hash, so no result moved.

The fourth was repaired differently. external_thinned.py now takes its seed and its
output path from the environment, so a short exploratory run cannot overwrite the
deposited result, which is the failure of D51 and D55. A new mc_error_check.py reruns the
deposited code at 10,000 draws across seeds through that scratch path. Six seeds give
0.0079 to 0.0113, a spread of 0.0034. The deposited range is wider than the one the
manuscript claimed and moves the third decimal rather than the fourth, so section 2.9
understated the instability it was describing. That sentence now cites the deposited
range and rests its precision claim on the deposited Monte Carlo half-width of 0.00019
rather than on an undeposited comparison between generators.

run_verification.sh builds both derived deposits.

Changed one reported value, the low-draw range in section 2.9, from an unverifiable
figure to a deposited one.

## D57 The central contrast moved the host rule as well as the label construction

Section 2.8 states that rows are restricted to assays in human hosts before any label is
formed. That is true of the three per-family label sets. It is not true of the pooled
arm. The pooled side of the headline comparison is construction A of
label_construction_decomposition.py, the epitope_search structure-level route, which has
no per-row host field and so cannot carry the restriction; its per-assay twin,
construction C, does not apply it either. human_host appears in only two scripts of the
deposit, and the decomposition is not one of them.

So the comparison that carries the paper moved two things: which assay families supply
the labels, and whether non-human rows are included. Section 2.8 sets the standard the
comparison failed, saying that a contrast which moves three things cannot attribute an
effect to any one of them.

One fact limits the damage. The restriction removes none of the 119 MHC class II binding
rows, so the per-family arm is identical with or without it and only the pooled side can
move. The question is therefore whether the pooled detection survives when the pooled
side is restricted too.

A new control, pooled_host_control.py, rebuilds the per-assay pooled construction with
and without human_host and reruns the same residue-class test at 200,000 draws. The
unrestricted arm reproduces the deposited result, six of eight configurations surviving
Holm with a smallest adjusted value of 0.0012 against the deposited 0.0011 at 1,000,000
draws, which validates the control. The restricted arm gives 69 positive and 48 negative
windows across six evaluable classes, and five of eight configurations survive, smallest
adjusted value 0.0162.

The contrast holds. Under one host rule applied to both arms the pooled construction
still detects and the single-family construction still does not. The confound weakens the
pooled side, from six survivors to five and from 0.0012 to 0.0162, and it does not
reverse the comparison.

This was found by a reviewer reading the code rather than the prose, because no number in
the manuscript is wrong: the defect was that two arms of one comparison were built under
different rules and the paper said they were not.

Changed no reported value. Adds a control that the comparison needed and did not have.

## D58 The tail convention was described rather than deposited, and the headline rested on it

Section 2.9 states that the inclusive and exclusive tails are not interchangeable and
that the exclusive tail moves one configuration by 0.02. Neither value was deposited. The
convention is not a detail here: the matched configuration has an inclusive p of 0.00999
and a Holm value of 0.0799 across eight, so an exclusive p below 0.00625 would carry the
family-of-eight verdict from non-detection to detection. The paper's central negative
result rested on a number that no file held.

external_thinned.py now counts both tails in the same pass and deposits
p_stratified_exclusive beside p_stratified, together with the number of draws landing
exactly on the observed deviation, which is what makes the two differ.

At 1,000,000 draws the matched configuration gives 0.00999 inclusive and 0.00954
exclusive, with 446 draws on the observed deviation. Holm across eight is 0.0799 and
0.0763. The gap is 0.0004 where 0.0037 would have been needed, so the verdict holds under
either convention, and it now holds against a deposited number rather than an assertion.

The described 0.02 is confirmed as the largest move across the family, not a typical one:
the eight configurations move between 0.0004 and 0.0199, with the largest on the fully
tied ESM-2 8M configuration. The sentence was right and unverifiable; it is now right and
checkable.

Changed no reported value. Deposits the quantity on which the headline verdict depends.

## D59 Four statements that the code contradicts

A specialist reading of the predictor and language-model Methods against the scripts
found four descriptions that the code does not implement, none of which moved a number.

Section 2.7 described each per-assay row as carrying a scalar assay name. The field is
assay_names and it is a list in every cached row: of 1,535 rows, 364 carry more than one
name and one carries ten. The code stringifies the list and tests for a substring, which
is why multiple names never broke it, and why the misdescription survived.

Section 2.7 described the MHC class II binding family as built from rows with class II
recorded and a binding assay, excluding ligand presentation. The code applies no positive
requirement that the assay be a binding assay. It takes every class II MHC ligand row
whose assay names do not contain presentation, which is an exclusion and a weaker rule
than the prose.

Section 2.2 described the log softmax as taken over the amino acid vocabulary. The field
every analysis reads is per_residue_full33, computed over the model's full 33 token
vocabulary. A 20 residue variant, per_residue_std20, is deposited beside it and is used
by nothing.

Sections 3.1 and the Figure 1 caption attributed the percentile degeneracy to the
percentile transformation. A monotone transform of a continuous score introduces no ties.
The service rounds the rank it reports: across 528,309 class I values it returns at most
two decimal places and 76.22 percent carry none, and across 522,801 class II values it
returns one or two. The rounding is the mechanism, and the figure and the text named the
wrong one.

All four counts are now deposited in results/prose_support_counts.json and the four
passages are rewritten. Changed no reported value.

## D60 A deposited script read an input from outside the deposit and skipped it in silence

design_sensitivity.py read its tie-floor input from ../audits/2026-12-27/ , one level
above the repository root. git ls-files confirms the file was never tracked, so no
cloner received it. The read was guarded by a bare existence test while the write at the
end of the file is unconditional: on a fresh clone the branch was skipped with no message
and a weaker result overwrote the deposited one, with nothing in the output to say that
analysis A had not run.

The input is now carried at iedb_epitopes/inputs/ and a missing input raises instead of
skipping. Rerunning gives results/design_sensitivity.json byte for byte, so the local run
had been reading the same bytes all along and no deposited value changes. What changes is
that the deposit now reproduces away from this machine.

## D61 The deposit named the quantity by the two names the manuscript corrects

Section 2.3 is given over to establishing that the ESM-2 score is neither a wild-type
marginal nor a pseudo-log-likelihood. Four places in the deposit called it both: two
comments in R/verify_all.R, one in esm_arm/score_haplotypes.py, one in
iedb_epitopes/external_validity.py, and the free-text note field of
esm_arm/esm_haplotype_scores.json. A reader checking the prose against the code would
have found the code contradicting it.

All five renamed to the mean log probability of the observed residue. The numeric digest
of the scores object in the data file is unchanged, so only the annotation moved.

## D62 The detectable area was interpolated on a coarse grid and carried no interval

Section 5 reported eight detectable-area values and one power value. Each came from a
critical value estimated at 20,000 permutation draws, a power curve evaluated at eight
points spaced 0.05 apart, and a linear interpolation between the two points bracketing 80
percent power. The power curve is concave where it crosses 0.8, so interpolation on a
grid that coarse returns a crossing above the true one. None of the nine values carried
an interval, in a manuscript whose own standard is that a result which moves with the
seed is not a result.

iedb_epitopes/detectable_convergence.py now locates the crossing by bisection at 200,000
null draws and 60,000 replicates per point, across three seeds. It first reproduces the
deposited critical values with a standard library reimplementation and refuses to deposit
anything if that gate fails; the gate passed on all four families, reproducing
0.1615/0.2188, 0.2667/0.3718, 0.1648/0.2308 and 0.1387/0.1933 exactly.

Every one of the nine values was high. The MHC class II binding family moves from 0.726
and 0.783 to 0.720 and 0.778, the T cell family from 0.691 and 0.740 to 0.690 and 0.740,
the fusion protein antibody family from 0.717 and 0.770 to 0.715 and 0.769, and the
hemagglutinin antibody family from 0.830 and 0.905 to 0.825 and 0.895. The power to
detect an effect of the observed size moves from 0.446 to 0.468, interval 0.464 to 0.474.
The widest spread across seeds is 0.003, so the values are now reported to three decimals
and the fourth is not claimed.

Nine reported values changed. The conclusions they support are unchanged: the largest
observed median of 0.7148 still sits below the 0.778 the design would need, and the power
at the observed effect is still under one half.

## D63 Two concentration limitations that are one, and two families that are not independent

Section 3.5 reported that 99 of the 106 binding rows were measured on HLA-DRB1*01:01.
Section 5 reported that 99 come from one reference. These are the same 99 rows.
Cross-tabulating reference against molecule on that family gives four combinations in
total: reference 8671631 with HLA-DRB1*01:01, two references with the HLA-DR1 serotype,
and one with HLA-DRB1*11:01. Molecule and source are completely confounded, so the
matched single-molecule comparison is equally a comparison against one laboratory's
panel, and the gap between it and the aggregated rules cannot be attributed to the
molecule rather than to the source.

Worse, section 5 stated that one reference supplies 99 of the 101 antibody rows and 107
of the 118 T cell rows, which reads as one reference behind both. The deposited gate 3
shows otherwise: the antibody family is dominated by reference 1383402 at 0.9802, while
the binding and T cell families are both dominated by reference 8671631, at 0.934 and
0.9068. The two that share a source are not independent evidence, so the three families
are not three independent opportunities to detect agreement, and the earlier sentence
both misattributed the antibody source and hid the one that matters.

Both passages rewritten; the cross-tabulation deposited in
results/prose_support_counts.json. Changed no computed value.

## D64 An experiment reported in the Abstract and Conclusions with no Methods

The size-matched subsampling that separates construction from sample size appeared in the
Abstract and in the Conclusions, with its 500 replicates and its 69.8 and 30.2 percent,
and in no Methods section. A reader could not have reproduced it from the paper. Section
2.9 now describes the draw, the retained negatives, the discordant-pair comparison, the
held constants, the replicate count, the seed and the permutation count, and names the
deposit.

## D65 A panel-membership claim that is false for one of three molecules

Section 3.5 stated that all three label molecules are in the panel. The class II panel is
specified at four-digit resolution and the HLA-DR1 serotype is not in it: of the three,
only HLA-DRB1*01:01 and HLA-DRB1*11:01 appear among the 27. The six rows measured against
the serotype have no matching panel member. The sentence now says which two are present
and why the third is not.

## D66 Headings, titles and summaries that outran or contradicted their own sections

A pre-submission editorial pass found eleven statements that the body does not support. A
section heading said the apparent detection does not survive either correction, where the
section reports six of eight surviving under one correction and the alternative family
giving 0.0400. A figure title asserted that no configuration is distinguishable from
chance, which is the null the design cannot assert. The Conclusions stated that the gap is
not an artifact of positive count and retracted it two sentences later. Two passages said
a single molecule generally outperforms an aggregate, where 14 of 27 exceed the weakest
rule. The Conclusions compared a window-unit area of 0.7656 against a class-unit
non-detection. The Abstract asserted that subsampling attributes the gap partly to
construction, which the Conclusions decline to conclude, and quoted a resolution range of
0.27 to 1.00 where 0.27 is the fusion protein value and hemagglutinin is 0.60. Table 1 was
titled as every configuration and holds seven. One cross-reference pointed at the section
containing it.

All eleven rewritten to what the sections support. Section 5's hemagglutinin antibody
sentence also said 48 positives sit across three evaluable classes; the deposit shows nine
of them do, with the other 39 in classes holding no negative, and the sentence now says so.
Section 2.11's tie-floor sentence attributed the attainable floor to the tie structure
when the floor is set by the draw count, and no longer quotes a value for it. Section 2.9
now states the exception under which a Holm family holds seven rather than eight.

## D67 Superseded figure code beside the live code

figures/src/ held fig1.py, fig2.py, fig34.py and fig5.py from an earlier figure set
alongside make_figures.py, which draws all eight current panels. The old scripts read
result fields that later repairs renamed. Moved to figures/src/superseded/ with a README,
rather than deleted, because an earlier register entry cites fig5.py and fig34.py by name
when recording what was checked against them.

## Checked and found clean in the same pass

Reference 19 was reported as misspelling Nielsen. PubMed indexes the fourth author of
PLoS Comput Biol 2006;2(6):e65 as Nielson, Morten, which is the published byline. The
reference is correct as written and was left alone.

Section 3.4 was reported as quoting p values from a null that section 2.6 calls invalid.
It quotes intervals obtained by resampling input sequences, which is what section 2.6
prescribes, and its two orderings hold across the whole interval: 0.2232 against 0.2941 on
fusion protein and 0.4669 against 0.2941 on hemagglutinin. No change.

The two ESM-2 selection arms were checked for direction after one was found to use a
function named seltop_high while decomposition.py defines a seltop that selects the
lowest. Both ESM arms select the highest mean log probability, which is the most expected
window under the model and matches the negated orientation of section 2.2. They agree.
The direction was simply never stated, and section 2.4 now states it.

## D61 addendum The deposited R output predates the rename

R is not installed on the machine where D61 was repaired. R/verify_all.R now prints the
corrected header, while R/r_verification_output.txt line 13 still reads "== ESM-2
wild-type marginal, window 9 mean", because that file is evidence of the run that produced
it and is not edited by hand. D51 records what happened the last time a deposited R output
was overwritten by a machine that could not run R. compare_r_output.py splits the output
on a different string, so the comparison is unaffected, and the discrepancy clears itself
the next time the runner executes where R is available.

## D68 HLA allele names rendered without their asterisks in the Word build

Every HLA allele name in the manuscript is written in standard notation, HLA-DRB1*01:01.
Pandoc reads the asterisks as emphasis markers, pairs them across the line and drops them,
so the built Word file rendered HLA-DRB101:01, DRB115:01, DRB104:01, DRB104:05,
DRB5*01:01 as DRB501:01 and DPA1*03:01/DPB1*04:02 as DPA103:01/DPB104:02. Which names
survived depended on whether a line happened to carry an even number of asterisks, so some
rendered correctly and some did not, in the same document. None of these is a valid allele
name as rendered.

The same mechanism removed both asterisks from the documented retrieval query, leaving
parent_source_antigen_source_org_name=like.easles in the rendered Methods, which does not
describe the query that was run and could not be pasted into the API.

Found by reading the rendered PDF rather than the markdown, which is the only place the
defect is visible: the source was correct throughout. Twenty three allele asterisks and the
two in the query are now escaped. The reference list's own emphasis and its bold volume
numbers use asterisks legitimately and were left untouched, which the rebuilt file confirms.

Changed no reported value, and changed every allele name a reader would have checked.

## D61 addendum, resolved

R was installed and the arm re-executed, so the discrepancy described in the addendum is
closed. See D69.

## D69 The R arm had not been executed since the rename, and recorded no interpreter

Two gaps closed together. R/r_verification_output.txt still carried the header renamed
under D61, because the machine holding the deposit had no R; and the output recorded
neither the R version nor the platform, so a reader could not tell which interpreter
produced it or whether a rerun used the same one.

R 4.5.3 was installed for the workspace and the arm re-executed. The run exits zero in
about twenty seconds and the diff against the deposited output is exactly one line, the
renamed header. All 156 numbers are identical.

That identity is worth more than the header. The deposited output was produced on x86-64
and this run is aarch64, under a different R release, so the base R arm now demonstrably
reproduces every quantity across both CPU architecture and interpreter version. The
earlier deposit established agreement between two implementations on one machine; this
establishes that the R arm's arithmetic does not depend on the machine. compare_r_output.py
is unchanged at 28 bounds, maximum deviation 0.0104 against a seed envelope of 0.0193, and
compare_implementations.py at 74 comparisons with no disagreement.

verify_all.R now prints the R version string and the platform as its first line, so every
future output carries its own provenance. The output is 34 lines rather than 33.
compare_r_output.py keys on a string and not on line numbers, so it is unaffected.

The R installation lives in the workspace home and not in the deposit, which is correct:
the deposit must not carry a machine-specific interpreter path. run_verification.sh needs
Rscript on PATH to reach it and otherwise takes its existing branch, leaving the deposited
output untouched, as D51 requires.

Changed no reported value. Replaces an assertion about the R arm with a demonstration.

## D70 D59's first finding was wrong, and the sentence it changed was correct

This entry reverses part of D59. It is recorded in full because a register that
records a correction without recording its reversal is a false record.

What D59 claimed. That section 2.7 described each per-assay row as carrying a scalar
assay name, that the field is a list, and that of 1,535 rows 364 carry more than one
name and one carries ten. The manuscript sentence was rewritten accordingly and
results/prose_support_counts.json was deposited in support of it.

What is true. build_labels_stratified.py reads assays_tcell.json, assays_bcell.json and
assays_mhc.json at its lines 14 to 16. Those three tables hold 2,079, 1,256 and 263 rows,
3,598 in all, and every row carries exactly one assay name. The maximum on any row is
one and the number carrying more than one is zero. The original sentence was correct.

How the error was made. The check globbed iedb_epitopes/cache/, which holds the
epitope_search structure records. Section 2.7 counts those as 1,535 structures, which is
exactly the row count the check returned, and section 2.8 already states two sentences
earlier that "the array fields of epitope_search are deduplicated sets of distinct values
rather than parallel per-assay arrays". The check therefore measured the deduplication
the manuscript already describes and attributed it to a different table. The code that
opens the per-assay tables was never consulted. The deposited result carried the key
cached_per_assay_files, whose own name encodes the mistake.

Repair. The manuscript sentence is restored, with the one defensible refinement that the
name is held in a one-element list rather than a bare string, so the code's string
coercion is defensive rather than necessary. assay_name_cardinality in
prose_support_counts.py now reads the three per-assay tables and records which script
reads them and at which lines, so a reader can see the artefact consulted.

Found while repairing this entry. reported_rank_precision read only the class I cache
while the manuscript quotes a class II figure as well. The function now reads both, under
the rank column each set of responses carries, and deposits 528,309 class I values at a
maximum of two decimal places with 76.22 percent carrying none, and 522,801 class II
values at a maximum of two. Both figures in section 3.1 now trace to the deposit; before
this only the class I figure did.

Changed a reported description back to what it had been, and gave two figures a deposited
source they did not have. The other three findings of D59 stand and were verified against
the correct sources: the class II binding family is defined by a substring exclusion with
no positive binding requirement, read from build_labels_stratified.py itself; the softmax
support is the full 33 token vocabulary, read from the deposited field names; and the
percentile degeneracy comes from the rounding of the reported rank.

## D71 The pooled arm's source provenance was never computed, and it changes what the contrast is

Section 2.8 states that the source reference of every assay row contributing a label was
recorded "so that dependence through shared provenance can be read from the deposit rather
than assumed absent". gate_3_reference_provenance records that provenance for the three
assay families and not for the pooled construction, which is the detecting arm of the
central contrast. Internal co-author review asked for the pooled composition under point M8. It is
computed here from classII_external_labels.json, which retains structure_ids per window,
and measles_epitopes_raw.json, which maps structure_id to pubmed_ids.

The two arms rest on different studies. The 112 unambiguously labeled fusion protein
windows of the pooled set draw on 12 distinct references and are dominated by PMID
42229425 at 88 windows, a share of 0.7857. PMID 8671631, which supplies 99 of 106 binding
rows and 107 of 118 T cell rows, touches 15 of the 112 pooled windows, a share of 0.1339.
PMID 7870057, third at 17 windows, is a BALB/c H-2d study, present because the pooled route
carries no host field.

PMID 42229425 is Tarke A, Macias M, Morales CF, et al. Comprehensive mapping of human CD4+
T cell epitopes for Nipah and measles as prototype Paramyxoviruses. Cell Rep Med
2026;7(6):102838, doi 10.1016/j.xcrm.2026.102838. It synthesised 970 overlapping 15-mers
spanning all measles proteins, tested them in 21 HLA-typed donors covering 25 DRB1
variants, and reports that it increased the number of measles epitopes in the IEDB more
than fivefold against the content surveyed in October 2025. It is not cited anywhere in
this manuscript.

What the class requirement removes. Of the 112 pooled labeled windows, 88 carry IFN-gamma
ELISPOT, 19 proliferation by 3H-thymidine, 17 purified MHC competition binding, 17 ELISA
and 4 intracellular cytokine staining, and 93 of the 112 carry no recorded MHC class
against 19 that do. The step described in section 2.8 as requiring a recorded MHC class,
which takes the labels from 112 to 24, is in substance the removal of a 2026 T cell
recognition dataset that does not annotate restriction.

Consequence for the central claim. The detecting arm is dominated by IFN-gamma ELISPOT
recognition across an HLA-diverse donor cohort; the non-detecting binding family is
dominated by purified-MHC competition binding on a single molecule from one 1996 study.
Panel-aggregated percentile ranks agree with the first and not with the second. The
contrast the manuscript attributes to label construction is confounded with the source
study, the assay modality, the target quantity and the donor HLA diversity, and the design
separates none of them. The claim that label construction changed the verdict is not
identified. What is identified is that admitting different assay rows changed it, and in
this dataset those rows are a different and much larger study measuring a different
quantity.

No reported value changes. The interpretation of the paper's central result does.

Also found: section 2.7 states no retrieval date. Given that one reference in the label set
reports a fivefold increase in IEDB measles epitope content during 2026, the retrieval date
is load-bearing and must be stated.

## D72 Determinism demonstrated, and one reported identifier error rejected

Determinism. Section 2.4 asserted determinism, then said the settings were intended to
achieve it, then said no repeat run was deposited, then named the omission in section 4:
three registers in three sentences for the cheapest check in the study. The repeat was run
independently of the scoring code, re-scoring all four checkpoints on both proteins under
the stated settings and comparing against the deposited per_residue_full33 vectors. All
eight combinations reproduce bitwise, maximum absolute difference exactly zero, under torch
2.16.0 and transformers 5.27.1 on CPU with one sequence per batch and no padding. Deposited
in results/determinism_independent.json with its environment. Section 2.4 now states the
demonstrated result and the admission has been removed from section 4.

Rejected, with evidence. A specialist review reported that the single non-DR1 binding row
is annotated HLA-DRB1*11:01 while its source, Demotz et al. Clin Exp Immunol
1998;114(2):228-35, is titled for a DRB1*1103-restricted nucleoprotein determinant, and
inferred either a misreading or an upstream curation error. Reading assays_mhc.json, the
table build_labels_stratified.py opens at its line 16, that reference contributes three
rows: HLA-DRB1*11:01 on nucleoprotein peptide PDTAADSELRRWIKY recorded negative,
HLA-DRB1*11:03 on the same nucleoprotein peptide recorded positive, and HLA-DRB1*11:01 on
fusion glycoprotein F0 peptide GDLLGILESRGIKAR recorded positive. The row that enters the
binding family is the fusion protein row, and it is genuinely annotated *11:01. The
manuscript is correct as written and was left unchanged. This also answers why a
nucleoprotein paper supplies a fusion protein row: it assayed both antigens, and only the
fusion row maps.

Changed no reported value. Replaced an assertion with a demonstration and refuted a
reported defect.

## D73 Discussion ranked incomparable quantities, compared areas across sets of different size, and restated the Introduction

Four defects in one pass, all introduced by earlier drafting rather than by code.

First, section 4 opened the label-composition paragraph with "it is the largest". The three axes are not measured on one scale: haplotype sampling and allele aggregation are reported as Jaccard agreement between selected window sets, label composition as an area against external labels. No ordering between a set-agreement coefficient and an area is defined, so the superlative asserted a comparison that the design does not support. Replaced with the property that distinguishes the axis without ranking it, that it changes a verdict rather than a selection, and with an explicit statement that the three are not comparable in size.

Second, the same paragraph described the class requirement and the family restriction as moving the area "by a similar amount". The two steps are computed on sets of 112, 24 and 101 windows. Deviations of 0.0746 and 0.0766 on sets differing fourfold in size are not a similar amount in any sense that bears on the claim. The phrase is removed; the chain is now reported with its window counts.

Third, the mechanism was absent. The provenance computation deposited as D71 establishes it: the pooled arm is dominated by one systematic class II map, 88 of 112 windows, whose rows are IFN-gamma ELISPOT recognition across 21 HLA-typed donors and which records no MHC class, while the binding family is dominated by purified-MHC competition on a single molecule from one 1996 study. Source, assay modality, recorded class and construction rule move together, so the paragraph now names all four and states that the design separates none of them.

Fourth, the Introduction's protein-language-model paragraph carried five claims with five citations that the Discussion restates with the same citations. The Introduction now cites the group and points to section 4, which is where the argument is made. Reference 9 was left cited only inside a hyphen range; it is now an explicit list, and the reference list re-verifies at 34 entries, contiguous, every entry cited and every citation listed.

The Table 4 note reproduced section 2.9's permutation protocol clause for clause, 332 words against the 279 it now carries, and its last sentence had lost its subject during an earlier repair. The note now states what the columns mean, points to section 2.9 for the test, gives the evaluable-class tallies and the positive and negative counts of the evaluable subset, and the matched-configuration sentence has its subject restored.

Two absence claims, one in section 1 and one in section 4, asserted that no treatment of overlapping-window dependence was found. No search method was stated for either. Both are now claims about what the authors are aware of.

Verification after the pass: 0 em dashes, 0 comma splices in the body, 25 sections with no cross-reference to a section that does not exist, 8 figures and 4 tables all captioned, 34 references contiguous and reciprocally cited, no draft-history phrasing, Methods to Results word ratio 1.11 against 1.28 before the pass. R 4.5.3 on aarch64 reproduces all 156 deposited numbers, the two implementations agree on 74 comparisons, the R bound comparison gives a maximum deviation of 0.0104 against a seed envelope of 0.0193, and the manifest verifies 2,050 files with 0 changed and 0 missing.

## D74 The abstract named the model axis and then reported no result for it

Found by re-running the claim and design audit after the title and several claims changed, which that audit requires.

Gate 1 passes. The title's first clause states that allele aggregation perturbs the selected set more than real haplotype variation does. Both axes are varied singly on a common outcome, the Jaccard agreement of the selected window set against the reference selection, and the data axis draws ten sequences from the distinct haplotype set rather than bootstrapping one estimator, so the comparison is between two factors and not between a rule change and a noise band. It holds in all eight arm by unit comparisons, aggregation between 0.1795 and 0.4188 against haplotype sampling between 0.7083 and 0.9091, with no interval overlap.

Gate 8 failed. The abstract named three axes varied singly, haplotype sampling, allele aggregation and ESM-2 checkpoint, then reported a result for one pair only. The omitted axis is the one that qualifies the headline: on fusion protein the checkpoint gives 0.2032 at the window unit and 0.2198 at the residue unit, at or below every aggregation rule on that protein, which section 3 states and the abstract did not. A reader of the abstract alone would have concluded that allele aggregation is the dominant pipeline perturbation. The abstract now reports that the checkpoint also perturbs the selection further than real haplotype variation does.

The first repair was itself wrong and was caught before the rebuild. It read "as does the ESM-2 checkpoint on fusion protein", which implies the statement fails on hemagglutinin. It does not: the checkpoint perturbs more than the haplotype draw in all eight arm by unit comparisons, 0.4550 and 0.4947 on hemagglutinin against 0.7083 to 0.9226, and 0.2032 and 0.2198 on fusion protein against 0.7917 to 1.0000, with no interval overlap in any of the eight. The protein restriction is removed. Abstract 197 words against the 200-word limit.

No title change follows. The title claims a two-way comparison that holds without exception and does not assert that aggregation is the largest axis.

## D75 Repetition pass, and one duplication this session introduced

Internal co-author review reported repeated passages without locating them. Rather than work from a list, overlap was measured directly: every run of ten consecutive words shared between any two sections was enumerated. The count fell from 55 to 43, and what remains is either the title, abstract, discussion and conclusions stating one claim at one level, which the claim and design audit requires, or a table note repeating a fact its own reader needs.

The duplication in section 3.8 was introduced by this session. Section 3.8 was added earlier today and restated section 2.9's sentence almost word for word, "the subsample forms 1,296 discordant pairs against the family set's 1,998, so it is not the easier comparison", together with the draw count and seed. This is a failure of the gate that requires grepping for a fact before inserting it. Section 3.8's version carried a qualification section 2.9 lacked, that the comparison is equal on pair count although the standard error of the area differs, so the careful version was kept in Results and the flat claim and the draw parameters were removed from Methods, where the design belongs.

The decomposition chain was stated in Methods, Results and Discussion, and one of its values in Table 4 as well. All five constructions were re-verified against results/label_construction_decomposition.json before anything moved: 112 labels and 0.7656 pooled with no class requirement, 19 labels and 0.7557 for the structure source with a class required, 24 labels and 0.6910 for the per-assay source with a class required, 27 positive and 74 negative windows and 0.6144 for the single family, and 199 windows compared with none carrying a different label. Methods now states the design and defers; Results carries the chain once and adds what neither section had, that the two area changes of 0.0746 and 0.0766 are computed on label sets of 112, 24 and 101 windows and so establish no ordering between the steps.

Two conclusions were asserted twice. Figure 4 and section 5 both stated that the control supports about half the panel exceeding the weakest aggregation rule rather than the assayed molecule being distinguishable; section 5's copy is removed, its preceding sentence already carrying the limitation. Figure 4 and section 5 both counted the 99 of 106 binding rows from one reference; section 5 now states the consequence and refers to the figure.

Section 2.8's claim that the recorded class requirement is the operative step at least as much as the family restriction was removed. It rests on comparing area changes across label sets of different size, the same defect D73 recorded in the Discussion, and it was a conclusion stated in Methods.

Two findings did not survive checking. Section 3.7 was reported as wholly contained in section 5; it is not, because section 5 defers to it by cross-reference and adds the inference that training-set membership is not excluded. Table 3's haplotype column does duplicate eight of Table 2's cells, and Figure 4 and Table 4 both tally evaluable classes, but a comparison table needs both of its sides and a table note must let its own reader judge the medians, so both were kept. Renumbering to merge Table 3 was rejected for a further reason: entries in this register name Tables 3 and 4 as the manuscript numbers them now, and the record is not rewritten.

One terminology defect was found while checking: the Discussion's recommendation used "distinct sequences" and "distinct haplotypes" for the same draw unit inside one sentence, in a paper whose subject is that the draw unit matters. Made consistent with Table 3 and section 6.

After the pass: 0 em dashes, 0 comma splices, no dangling cross-reference, 34 references contiguous with none uncited, abstract 197 words, Methods to Results word ratio 1.05 against 1.28 before today and 1.11 after the first pass, body 12,690 words.

## D76 Three results carried in working notes, two of them wrong, now computed and deposited

Three quantities had been computed during the work and were to be written into the manuscript. Checking them against the deposit first, as the standing rule requires, changed two of them and found one that was never computed at all.

The mapping-loss counts verify. Of the assay rows surviving the human-host constraint, 106 of 119 MHC class II binding rows, 128 of 299 T cell class II rows and 236 of 415 antibody rows carry a label on either protein after mapping to the project consensus by exact fifteen-mer identity. Read from results/external_labels_stratified.json, sets/<family>/assay_rows_mapped against host_constraint/<family>/rows_after. Section 2.8 reported what the host constraint removes and not what the mapping step removes, which is the larger loss in two of the three families.

The host breakdown verifies and is stronger than the note recorded. Of the 508 T cell class II rows the host constraint removes, 487 are mouse. More to the point, no removed row in any family comes from an HLA-transgenic strain, whose restriction a human class II method could predict. That is what justifies removing every non-human row rather than triaging them, and section 2.8 had only a pointer saying the counts were deposited.

The inter-family overlap was never computed. The working note carried pairwise Jaccard values of 0.9902, 0.9238 and 0.9151 with 97 windows common to all three families. No deposited file holds them. They were computed for this entry by iedb_epitopes/interfamily_overlap.py, which reads the deposited label sets and adds no retrieval and no further filtering, and deposited as results/interfamily_overlap.json. On fusion protein the pairwise values are 0.9706 for binding against T cell, 0.9238 for binding against antibody and 0.8962 for T cell against antibody, and 95 windows carry a label in all three. Two of the three noted values were wrong, and 97 is the binding against antibody shared count rather than the three-way intersection.

The first version of that script returned zero for every family. It filtered labels by testing the stored value against 0, 1, True and False, where the deposited label is an object whose unambiguous field holds pos, neg or mixed. The zeros were printed before anything was written, which is why the error did not reach a deposited file. Corrected to read the unambiguous field.

The computation also supplies a number the manuscript asserted without one. Section 2.8 states that families are kept separate because pooling them destroys unambiguity rather than adding labels, and that a window unanimous within one family can be mixed across families. Of the 95 fusion protein windows labeled in all three families, 74 are unanimous within each family taken separately and disagree across families, so pooling the three would convert 74 labeled windows into mixed ones. The separation rule is now a measured fact.

One defect was introduced while inserting these and caught by reading the passage back. The new sentence on mapping loss was placed between "the binding family and every quantity computed on it are unchanged" and "It does more than remove rows", whose subject is the host constraint, so the pronoun then read as the mapping step. Replaced with the explicit subject. The whole manuscript was then swept for sentences opening with a pronoun after a full stop, eleven in all, and the other ten resolve correctly.

## D77 Four review checks computed, and what they did not change

Four analyses the submitted version did not contain. Three were requested in review and one, the vaccine strain comparison, needed a sequence that no file of this deposit held.

The positive inclusion list. The MHC class II binding family was defined by an exclusion, that the assay name does not contain presentation. Stated positively the rule admits two assay methods and no others, purified MHC competitive fluorescence at 114 of the 119 rows and purified MHC direct fluorescence at the remaining five, with 115 qualitative calls and four quantitative ones. Deposited in results/review_sensitivities.json.

Two alternative label rules, each rebuilt and re-tested rather than counted. Thresholding the quantitative values at 1,000 nM changes the call on all four rows that carry a value with a unit and takes the labeled set from 27 positive windows to 25, but the two windows affected begin at 254 and 314, both in residue class 14, which was never evaluable: the evaluable classes stay 1, 6 and 11 and the largest change in any class median is exactly zero. Reading Positive-Low as negative changes nothing because no row of this family carries that outcome, against five in the T cell family and 83 in the antibody family. Counting the rows a sensitivity touches is not the same as showing what it does to the statistic, which is why both were rebuilt. Deposited in results/m5_label_sensitivity.json.

The vaccine strain mapping. The sequences are UniProt P08362 and P69353, measles virus strain Edmonston, deposited as an input with lengths and checksums. The first accession tried for the fusion protein was wrong, taken from memory: P06940 is the canine distemper phosphoprotein. It was caught because the record was checked against organism, protein name and length before use, and the entries were then found by a search on the strain Edmonston organism. Against the consensus, vaccine strain hemagglutinin is 97.57 percent identical residue by residue but only 440 of 603 fifteen-mer windows are identical, 72.97 percent, since one substitution breaks all fifteen windows covering it; fusion protein is 99.27 percent identical with 495 of 536 windows agreeing. The labeled windows are almost all in the agreeing regions, 101 of 101, 101 of 101 and 100 of 100 on fusion protein and 78 of 79 and 10 of 10 on hemagglutinin, so the mapping bias is real for the proteins as wholes and absent from the labels used here. Deposited in results/vaccine_strain_mapping.json.

Leave one reference out. The 119 rows come from five references, one supplying 108. Dropping that one leaves 11 rows, two positive windows, no negative ones and no evaluable class, so the test cannot be run rather than returning a weaker value; dropping any of the other four leaves the labels and the evaluable classes unchanged. The effective number of independent sources is one.

Class resampling. Drawing the three evaluable classes with replacement, 2,000 draws at seed 42, gives 0.7148 for the matched configuration with a 95 percent interval of 0.6154 to 0.7510. Only three distinct medians are reachable, so the smallest two-sided tail any cluster resampling can produce here is 0.3333. This is the reason the test permutes labels within classes rather than resampling classes, which section 2.9 previously asserted without it. Both deposited in results/dependence_and_resampling.json.

Manuscript: section 3.9 added, 563 words, with the methods in sections 2.8 and 2.9. One placement defect was caught by reading the passage back: the rationale for permuting within classes was first written into the Table 4 note, where a table note would have carried a methodological argument, and was moved to section 2.9.

After the pass: 0 em dashes, 0 comma splices, 26 sections with no dangling cross-reference, 34 references contiguous with none uncited, abstract 197 words, Methods to Results ratio 1.04, body 13,849 words.

## D78 The masked marginal computed, and the estimator found to strengthen the language model result

A reviewer held that the deposited ESM-2 scores read the probability of the observed residue with that position visible to the model, and that without the masked marginal the negative language model result could not be interpreted. The premise is correct and the conclusion is not.

The masked marginal was computed for all four checkpoints on both consensus sequences, 130 minutes of CPU in all, and deposited in esm_arm/esm_masked_marginal.json with the consensus checksums. Each position in turn is replaced by the mask token and the log probability of the observed residue is read from that forward pass, which is the pseudo-log-likelihood term by term. The visibility bias is large: median probability of the observed residue 0.6481 to 0.8489 unmasked against 0.0580 to 0.1651 masked, an inflation of 1.5421 to 2.4011 nats.

Against the three single families the result is unchanged. Every class median stays between 0.3333 and 0.6374 under both estimators, and for the largest checkpoint on the MHC class II binding family of fusion protein the median falls from 0.6374 to 0.6032 when the bias is removed.

Against the pooled label set, where the largest checkpoint does reach a surviving value, the masked estimator strengthens it. The class median rises from 0.6863 to 0.7255 and the Holm adjusted value falls from 0.0490 to 0.0190, at 200,000 draws and seed 42, the draw count the deposited pooled arm uses. Five of eight configurations survive in both arms and the smallest adjusted value is 0.0162 in both, which is the matched single molecule configuration. The control holds: the four percentile rank configurations have identical class medians in the two arms to four decimal places, and the script checks for any unchanged configuration that moved and finds none. Their Holm values differ slightly because Holm depends on the whole family and the language model values changed, which is correct and not drift.

The unmasked values recomputed here reproduce the deposited esm_scores.json to within 1.1 times ten to the minus five across all eight checkpoint and protein pairs, computed from the sequences rather than copied, so the ESM arm now has an independent reproduction.

Two errors of this session are recorded with it. The first: the pooled arm was described in conversation as reaching an adjusted value of 0.0017. That figure came from a specialist report and was never checked against results/pooled_host_control.json, which holds 0.049. The deposited value is confirmed at 0.0490 by this run. The second, caught by reading the new text back against Table 2: the draft said the estimator swap perturbs the selection more than any aggregation rule. It does not. Lower Jaccard means more perturbation, and the estimator runs 0.3333 to 0.7391 against 0.1795 to 0.2632 for the aggregation rules, so every aggregation rule perturbs the selection further and the haplotype draw, 0.7083 to 0.9091, perturbs it less. The text now places the estimator between the two and says it is of the same order as the others rather than the largest.

A third defect was mechanical. central_claim_controls.py imports label_construction_decomposition.py itself and leaves that module's output file open, so a second import of it in the same process fails with a deadlock on the write. estimator_pooled_arm.py reuses the module object the first import created.

Manuscript: the estimator is reported in section 2.4 and compared in section 3.9, which now carries five checks rather than four.

## D79 Results carried in a figure caption and methods carried in the main text

Figure 4's caption held 1,138 words of results, and sections 2.8 and 2.9 held 2,613 words
of procedure that no result depends on reading in sequence. The caption's results were moved
into section 3.5 and the caption reduced to a title and a panel key; sections 2.8 and 2.9
became Supplementary Methods S1 and S2. The main text is now 13,723 words with 4,199 words
of supplementary methods. No number changed. Found while comparing the manuscript's sentence
structure against a published reference paper, which measured at a longer mean sentence
length than this manuscript, so the change is one of placement and not of compression.

## D80 One result reported at two arms, with the arm named in one place and not the other

Section 3.5, section 3.9 and the Abstract reported that five of eight configurations survive
correction on the pooled label set. Section 4 and section 6 reported six of eight. Both are
deposited in results/pooled_host_control.json and both are correct: five is the host-matched
arm, six is the unrestricted arm. Neither sentence in sections 4 and 6 named its arm, so the
manuscript contradicted itself on the face of it. Repaired by naming the host rule in both,
and by giving the unrestricted figure as the comparison it is rather than as the headline.
This is the defect class that check 10 of the correspondence audit exists to catch: a value
computed at two settings, reported without the setting.

## D81 Five sensitivity checks reported in Results and absent from the Discussion

Section 3.9 reported the alternative binding threshold, the Positive-Low exclusion, the
vaccine strain mapping, the leave-one-reference-out check and the cluster resampling. The
Discussion mentioned none of them. Two of the five bound the claim rather than supporting
it: dropping the one reference that supplies 108 of the 119 binding rows leaves no evaluable
class, and three clusters admit only three distinct medians, so no cluster-aware procedure
can return a two-sided tail below one third. A limitation reported in Results and omitted
from the Discussion is a limitation the paper has not taken a position on. Two paragraphs
added to section 4.

## D82 Multi-panel figures without panel letters, and a lettered figure never cited by panel

Figures 2, 3 and 5 are multi-panel and drew no panel letters, and their captions defined no
panels, so no sentence could cite one. Figure 4 drew letters a, b and c but the body cited
only "Figure 4". Panel letters were added to figures/src/make_figures.py, which required
hoisting the panel-letter style above the first figure that uses it, and the eight figures
were regenerated. Exactly the three edited figures changed; the other five regenerated
byte-identically, which is the check that the script is deterministic and that the edit
touched nothing else. Panel keys were written from the plotting code rather than from the
rendered image, and every defined panel is now cited in the body.

## D83 Two self-inflicted repetitions in the text written for D81

The Discussion paragraph written for D81 restated a sentence of section 3.9 in sixteen
identical words, and the Conclusions shared a thirteen-word clause with the Discussion. Both
were found by the shared-run detector run against the whole manuscript after the insertion,
not before delivery by a reader. Both were reworded. Recorded because a repair pass that
introduces the defect it is repairing elsewhere is the pass most likely to do it again, and
because the detector only caught them because it was run on the inserted text specifically.

## D84 A deposit state reported from the local tracking ref rather than from the remote

The session reported that commit 0b1ccab was on GitHub. It was not: the author's terminal
shows it being pushed afterwards, as d59c7af..0b1ccab. The claim came from the local
remote-tracking ref, which a truncated paste earlier in the session had left stale, and a
remote-tracking ref is not the remote. The deposit was not harmed, because the push then
succeeded, but the sequencing rule for this project forbids minting a Zenodo DOI before
verification is complete, and a remote state asserted from a local ref is not verification.
This shell holds no credentials for the private repository, so the remote cannot be checked
from here; the author's terminal output is the evidence and is cited as such rather than
presented as a check performed here.

## D85 A false claim about the deposit written into a figure caption during a repair

The panel key written for Figure 2 stated that no interval is deposited for the rows other
than model size. That is false: results/sampling_uncertainty.json deposits 95 percent
intervals for the input sampling arms at 2,000 resamples, seed 42, and Table 2 reports them.
The figure does not draw them, which is what the code shows and all that could honestly be
said. The sentence was written from the plotting code's behavior and generalized into a
claim about the deposit without opening the deposit. Corrected to state that bars are drawn
on the model size rows only and that the data axes carry an interval reported in Table 2 and
not drawn. This is the same error class as D80 and the reason gate 1 of the repair discipline
exists: the governing artefact for a claim about what is deposited is the deposit.

## D86 A measurement that silently excluded three sections and reported a clean result

The script written to measure the rewrite truncated the manuscript at the first table
heading in order to exclude table rows from the sentence statistics. The table sections sit
between Results and Discussion, so this dropped sections 4, 5 and 6 from every measurement.
It reported zero shared ten-word runs between sections, which was false and which looked
like a result. Caught because that zero contradicted an overlap measured minutes earlier.
The script now drops only the sections whose heading begins with Table, and asserts that the
Discussion and Conclusions are present in the measured text before reporting anything. A
measurement that cannot fail loudly is a measurement that will fail quietly.

## D87 The final rewrite, and what it changed

Captions for Figures 1, 3, 6 and 8 restated results the body already carries, and the panel
keys added for Figures 2, 3 and 5 duplicated definitions already in those captions, so each
was merged into one key and the duplicated results removed. Nothing was deleted from a
caption before checking that the fact survives elsewhere in the manuscript; that check is
recorded. Headings 3.8 and 3.9 named topics and now state findings. Section 3.8 reported six
survivors in the unmatched pooled set without naming the arm, the sibling of D80; the
subsampling applies no host rule, which results/construction_vs_power.json confirms at 64
positives and 48 negatives, so the arm is now named. One stranded sentence in Limitations was
merged into the sentence that said it better. Measured before and after by
audit/rewrite_measure.py: main text 12,054 to 11,875 words, 466 to 456 sentences, mean
sentence length 25.6 to 25.7 words, Methods share of Methods plus Results 32 to 33 percent,
unevidenced-claim screen 24 to 21 sentences, shared ten-word runs 17 to 17, values appearing
in three or more sections 5 to 5. Mean sentence length rose slightly because what was removed
was short caption sentences. The seventeen shared runs were examined one by one and left in
place: five are the abstract stating the headline claim, which it must, and the rest are the
Limitations arguing from facts that Results reports. Cutting them would have moved the metric
by making the Limitations unreadable, which Part 3 forbids.

## D88 The claim and design audit on v8, and a near miss on the wrong artefact

All ten gates of the claim and design audit were evaluated on this version and none failed.
Gate 1 was computed rather than argued: all four aggregation values lie below all four
haplotype values at both units, so the separation is complete across eight comparisons, and
the claim is of magnitude and persistence rather than of variance decomposition, which the
single-axis design could not support. Gate 2 asked whether the comparison is partly true by
construction, on the reasoning that measles hemagglutinin and fusion protein are conserved
and so a sequence axis would perturb little whatever the procedure. That was tested and
rejected: haplotype_diversity.py and results/haplotype_diversity.json record that the ten
drawn hemagglutinin haplotypes differ at a mean of 35.3 percent of their fifteen-mer windows,
up to 55.4 percent for one pair, and the fusion protein at a mean of 22.6 percent. The input
axis changes a third of the windows and barely moves the selection; the aggregation rule
changes no residue and moves it a great deal. The result is now in section 3.2.

The near miss is worth recording. The first computation of that diversity was run on
sampled_sequences.json, whose name fits and whose contents do not: it is the record draw, it
holds 6 distinct protein sequences among 10 for hemagglutinin and 7 among 10 for fusion
protein, and those repeats are the subject of section 3.3. Reported from that file the
pairwise identity would have run to 100 percent and the mean window difference would have
been understated. The error was caught by the 100 percent maximum, which cannot occur in a
distinct set. The governing artefact is haplotype_sequences.json, whose draw_unit field reads
"distinct haplotype, uniform over the distinct set". haplotype_diversity.py now asserts that
field and asserts that the drawn set contains no repeat, so the same substitution cannot pass
silently again. Gate 1 of the repair discipline exists for exactly this: name the governing
artefact before the claim rests on it, and do not take a file because its name fits.

## D89 Contradictions between the manuscript, the deposit, the README and the cover letter

A cross-document check was run after the author asked that these four tell one story with
nothing asserted that is not true. Five statements were false and are repaired.

The Data Availability Statement said the deposit reproduces every reported quantity through a
single runner script. Three recorded observations are not regenerated by it: the cached IEDB
responses, which the statement already carved out; results/determinism_independent.json,
which is an independent re-run of the language model scoring on another platform and
architecture, so one machine cannot reproduce it by construction; and
results/pilot_summary.json, which records the wall-clock time of its own run and which no
deposited script writes. The statement now names all three and says they are verified by
checksum instead.

results/determinism_independent.json was listed in the runner's GENERATED set, which exempts
a file from the manifest check on the grounds that the run rewrites it. Nothing rewrites it,
so the effect was that a recorded observation was neither reproducible nor verified. Removed
from GENERATED; it is in the manifest and is now checked.

The README claimed cache_discarded_D1 was deliberately excluded from MANIFEST.sha256. All 54
files are in the manifest and make_manifest.py has no exclusion rule. Including them is the
better arrangement, because evidence retained for a defect should not be alterable unnoticed,
so the README was corrected rather than the manifest.

The cover letter stated the former title, an unlabelled six of eight, fifty-eight register
entries, a manifest of 2,037 files, and a cross-reference to section 2.11, which no longer
exists after Methods 2.8 and 2.9 moved to supplementary. All five now match the manuscript
and the deposit. The README used one British spelling against the standing American rule.

Four checks in this pass flagged statements that turned out to be true, and each was left
alone: the four result files outside GENERATED are byte-stable, so being outside it means
they are verified rather than exempted; the README's 76 and 28 come from
r_python_comparison.json and are correct, the 74 that appeared to contradict them being a
different comparison in implementation_comparison.json; the runner needs no installed
packages, because model_size_axis.py imports only the standard library; and the manuscript
contains no British spelling, the apparent hits being analysis, analyses and analyst. A
line-based check also reported the scope limit missing from the README when it is present
and merely wrapped across lines. Recorded because a consistency pass that corrects true
statements does more damage than the contradictions it removes.

## D90 The internal co-author review closed out, including where the review was wrong

Every item of the review was checked against this version. The nine major items, the
placement of the subsampling result in Results, and all of the internal inconsistencies are
closed. Three were closed in this pass. The claim is now scoped with "in this dataset" as M1
asked, and the contradiction M1 identified between the abstract and the Conclusions no longer
exists. M3 is closed by naming the family of eight as the primary correction family and the
family of four as a post hoc sensitivity analysis rather than a second primary result.

The subsampling result asked for in section 2 of the review is reported in Results as counts,
349 of 500 subsamples and 151, rather than as the reviewer's 69.8 and 30.2 percent. The
numbers are the same and the counts carry the denominator, so the request is met in a better
form rather than verbatim.

On Emmelot et al., npj Vaccines 2025, 10, 36, the reviewer wrote that the abstract supports
neither "validated prospectively" nor twelve candidates per protein, and asked for both to be
reformulated. He was right about the first and wrong about the other two, and he said himself
that he had read only the abstract. The full text was retrieved and checked: it states that
epitopes were predicted "from seven proteins of MeV (Edmonston vaccine strain)" and lists "12
of F protein, 12 of H protein", so both counts are correct and are kept. The words
prospective and retrospective appear nowhere in the paper, and the design used polyclonal
T-cell lines from three recently vaccinated and two convalescent donors, so "validated
prospectively" was wrong and is now "tested experimentally". A reviewer's finding is a
hypothesis like any other and two of these three did not survive checking.

One item is not closed and cannot be closed from here. The review asked that the absence
claim be supported by a stated search: which databases, on what date, with which terms. No
such search is recorded in this deposit. The text says "We are not aware of a treatment in
that literature", which is a hedge rather than an assertion that none exists, and it is
honest as it stands. Closing the item properly requires running a documented search and
depositing it. Writing a search string that was never run would convert an honest hedge into
a fabricated citation, which is the one repair that must not be made.

## D91 Reference verification, and a false finding it produced

All 34 references were checked against Crossref, doi.org and PubMed. Every one of the 32
cited DOIs resolves. Twenty-eight are indexed in PubMed, and the DOI stored in PubMed equals
the Crossref DOI in every case. No reference is retracted, carries an expression of concern,
or has a published erratum. No title fell below 0.90 similarity when matched by DOI. Author
lists, journals, years, volumes and page ranges all agree with the registries. Two items are
not verifiable against any registry and are listed as such rather than given a constructed
DOI: Holm 1979, for which no DOI is registered, and the Westfall and Young book.

The pass reported one defect that does not exist. Reference 29 was flagged as citing the
NeurIPS 2021 proceedings while carrying the bioRxiv DOI, which would have been a venue and
identifier mismatch. The entry in fact reads "pp. 29287-29303. Preprint:
https://doi.org/10.1101/2021.07.09.450648". It cites the proceedings and labels the DOI as a
preprint pointer, which is correct practice. Its page range matches the publisher's own
BibTeX at proceedings.neurips.cc exactly. The finding came from an extractor that pulled the
DOI out of the entry without reading the word in front of it, and the flag was corrected
before anything in the manuscript was changed.

Five checks in this verification and the consistency pass before it reported true statements
as defects: the four result files outside the runner's GENERATED set, the README's 76 and 28,
the runner's package requirements, the absence of British spelling in the manuscript, and
this reference. Two further checks misfired on collective authors, reporting Greenbaum and
Harrow as missing from references 5 and 19 when both are correctly the seventh author under
"et al", because the check removed the collective author from the list before counting to
six. Nothing was changed on the strength of any of them. The pattern is worth recording:
across this work the automated checks have raised more false findings than true ones, so a
flag is a reason to open the governing artefact and not a reason to edit.

## D92 The absence claim replaced by a dated search

The Introduction asserted that no treatment exists, in the epitope-prediction benchmarking
literature, of the dependence between overlapping windows of the same protein. It was worded
"We are not aware of", which is honest but unverifiable: a reader cannot tell a thorough
search from none. The review asked that it name the databases, the date and the terms.

The search was run on 29 December 2026. Fifteen queries, ten in PubMed through E-utilities
and five in Europe PMC, are deposited verbatim in inputs/literature_queries.json with their
record counts. They returned 49 distinct PubMed records, screened on title and abstract, of
which 14 touched all three concept groups and none treated the claim: the matches were
overlapping peptides used as an experimental reagent, dependencies in the neural-network
sense, and clustering of molecules into groups. Europe PMC returned 484 records, screened on
title, with none matching.

The sharper test was the citation graph. The manuscript points to two general statistical
treatments, Obuchowski's clustered area estimation and Winkler's multi-level block
permutation. If either had been applied to epitope prediction, a citing paper would show it.
Of 475 retrieved papers citing the first and 279 citing the second, none does. One apparent
hit matched an immunology term only through prostate-specific antigen.

The closest adjacent work found is DEPTH, PMID 37364297, which handles overlapping groups of
sequential variants in a genome-wide sliding window. That is the same dependence structure in
a different field, and it concerns neither epitope prediction nor a within-protein area.

Limits are recorded with the result: PubMed was screened on title and abstract and no full
text was read; Europe PMC was screened on titles only, and only the first 100 records of each
query were retrieved against 2,089 reported, because its matching is fuzzy; the citation
graph is incomplete and returns at most 1,000 citing papers per target. A null search bounds
what was found and not what exists, and the sentence in the manuscript is worded accordingly.

results/literature_search.json is a dated observation, not a reproducible computation:
repeating the search returns different counts as the databases grow. It is therefore kept out
of the runner's GENERATED set and verified by checksum, and the Data Availability Statement
now names four recorded observations rather than three.

## D93 Survivor counts reported without the permutation depth that produced them

No mention of a survivor count anywhere in the manuscript named the number of
permutations behind it. Section 2.5 reported six of eight surviving with a smallest
adjusted value of 0.0011, and the Discussion reported five of eight at 0.0162
followed by the clause "without that rule the pooled set gives six of eight". The
two six-of-eight statements were not traceable to a run by reading the text.

results/central_claim_controls.json records permutations = 1000000 under seed 42 and
p_holm values 0.0011, 0.0017, 0.0024, 0.0233, 0.0311, 0.0346. results/pooled_host_control.json
records permutations = 200000, the host-restricted arm with 5 survivors and smallest_holm
0.0162, and the unrestricted arm with 6 survivors and smallest_holm 0.0012.

Repair: the permutation depth is now named at each survivor count, and the Discussion
states both depths and that they agree to their Monte Carlo resolution. No reported
value changed.

## D94 Training-set exposure asked of the supervised arm only

Section 2.7 was titled "Training-set overlap, not measured for the arm that needs it"
and addressed NetMHCIIpan-4.3 alone. The manuscript contained no occurrence of UniRef,
pretrain, pre-train, memorisation or "seen during", so the pretraining exposure of the
ESM-2 arm was never raised, although section 3.1 already carried the matching caveat
for the supervised arm. The asymmetry was introduced by this project and was not
reported by any reviewer.

Measured rather than asserted. UniProt was queried on 2026-12-30: hemagglutinin P08362
and fusion glycoprotein F0 P69353 are reviewed entries created 1988-08-01, with UniRef90
clusters of 604 and 152 members and UniRef50 clusters of 618 and 370. Recorded in
results/uniref_depth.json, with its retrieval script uniref_depth.py at the deposit root.

Two limits are stated with the result and repeated in the manuscript. The cluster sizes
are from UniRef at the retrieval date and are not the sizes in the release used to
pretrain any checkpoint, which predates it; and the deposit does not record which
sequences entered a given checkpoint's training release, so no exposure statistic is
reported and none is implied.

The section heading was changed to "Training-set overlap, measured for neither arm",
since it now covers both. The measurement also bounds the shallow-homolog caveat cited
in the Discussion from reference [12]: that reference concerns viral proteins lacking
evolutionary information, and these two families are not homolog-poor, which the text
now says.

## D95 Reversal: the D93 finding was correct in severity and wrong in diagnosis

The handling-editor rehearsal of 2026-12-29 recorded the two six-of-eight statements as
coming from two different pooled constructions, the structure-level route and the
per-assay route, that happened to yield the same count. That diagnosis was wrong, and it
was reached by comparing the two files' survivor counts without comparing their contents.

The unrestricted arm of results/pooled_host_control.json and the pooled set of
results/central_claim_controls.json carry the same evaluable classes, [1, 3, 8, 13], and
the same class medians, 0.768, 0.757, 0.7495, 0.7004, 0.68 and 0.6794. They are one
construction evaluated at two permutation depths, and 0.0011 against 0.0012 is Monte
Carlo resolution rather than a difference of method. The manuscript already stated the
underlying fact at section 2.5: with no class requirement the per-assay construction
reproduces the structure-level set exactly, 199 windows compared and none labeled
differently. That sentence was not read before the finding was written.

The defect in the manuscript was real and the repair in D93 stands. The rehearsal
document has been corrected. The entry is kept rather than removed, because an entry
recording a correction without recording its reversal is a false record.

## D96 The fifth survivor of the host-restricted arm is not stable under reseeding

The Abstract, section 2.5 and the Discussion all report that the pooled set rebuilt
under the human-host rule leaves five of eight configurations surviving Holm
correction. That fifth survivor is ESM-2 t33 w15 mean, whose adjusted value is
0.0490. Its raw value is 0.0123 and its Holm multiplier is four, so the verdict
turns on whether the raw value falls below 0.0125.

A permutation p value is a binomial proportion over the draws. At the deposited
200,000 permutations the standard error on 0.0123 is 0.000246, so the threshold
lies 0.81 standard errors away. A repeat under another seed returns four survivors
rather than five with probability 0.209 by the normal approximation and 0.211 by
direct simulation of 400,000 reseeded repeats. The count of five is therefore
inside Monte Carlo noise, and by this project's own standard a result that moves
with the seed is not a result.

Three things about the scope of this finding. The smallest adjusted value in the
same arm, 0.0162, is stable: it sits 42.5 standard errors from the threshold. Every
decision in the unrestricted arm is stable, the closest at 21.7 standard errors, so
the six of eight reported there is unaffected. And the finding concerns the count
alone, not the direction of the contrast, since the family set yields no survivor
at any permutation count examined.

Raising the permutation count would settle it: the flip probability falls to 0.035
at 1,000,000 and below 0.0001 at 5,000,000. That rerun may return four rather than
five, which is why it has not been run as a repair without the senior author's
decision. Until it is run, the honest report is the count with its uncertainty.

Found by the numerical reproducibility audit of 2026-12-30, not by any reviewer.

## D97 The pooled arm file omits the Monte Carlo half-width its sibling deposits

results/central_claim_controls.json records p_stratified_mc_half_width_95 on every
row. results/pooled_host_control.json records only class_median, configuration,
p_holm and p_stratified. The half-width is what makes D96 visible on inspection,
and its absence is why a marginal survivor sat unexamined in the file that carries
the manuscript's primary estimate.

The seed is also fixed in the source at pooled_host_control.py line 24 rather than
read from the environment, so the arm cannot be reseeded without editing the
deposited script. The permutation count is read from PERM_POOLED and the seed
should be read the same way.

Repair pending alongside D96, since both are settled by the same rerun.

## D98 Numerical reproducibility checks run and found clean

Recorded so that the absence of a finding is evidenced rather than assumed. Deposited
as verify_numerics.py, which reruns them and exits non-zero on any disagreement.

Accumulation order. The ESM-2 window means are sums of fifteen terms and so do
accumulate. Recomputed four ways for all eight checkpoint and protein combinations:
in the code's own order, with the operands reversed, with math.fsum, and in exact
rational arithmetic. All four return a resolution of 1.0000 in every case. The
minimum gap between distinct means runs from 1.366e-08 to 1.043e-06 against a
representable precision near 1.5e-16, a headroom of 1e8 at worst, so the distinct
count cannot move with summation order.

Distinct-value counting. decomposition.py line 91 and provenance_counts.py line 93
count resolution with set() over floats, which is bit equality. This is the defect
class that motivates the audit, and it does not bite here. The percentile rank
configurations are parsed from the service response onto a grid of 0.01, 0.1 and 1.0,
so their minimum gaps sit between 4.5e11 and 2.6e14 times the representable
precision. The allele panel has 27 members, an odd count, so statistics.median
selects an existing value rather than averaging two, and introduces no computed
value. Float and exact resolutions agree for every configuration.

Tolerance against precision. The permutation loop counts a draw as extreme when
abs(m - 0.5) >= d0 - 1e-12. The statistic is a median of per-class areas, each a
rational with denominator twice the pair count, with pair counts 12, 198, 224 and
204 at the evaluable classes. The observed statistic is exactly 353/504 and the
minimum gap between mathematically distinct attainable values is 1/753984, about
1.326e-06, six orders of magnitude above the tolerance, while one ulp of float
noise is about 5.551e-17, six orders below it. Classification was compared against
exact Fractions over 10,000 draws with no disagreement, and no draw fell inside the
tolerance band. The tolerance is correctly placed.

A correction to this audit's own first reading. The minimum gap was first measured
over the float values, which mixes genuine spacing with one-ulp noise between equal
rationals, and the tolerance was briefly judged to sit in the dangerous regime. The
exact reformulation showed the opposite. The float gap bounds nothing on its own.

Exact reformulation. A Jaccard index is one integer division and round-trips exactly
for every denominator tested. The attainable maximum area is a mean over a matrix
whose entries are 0, 0.5 and 1, equal to an integer over twice the pair count, and
numpy agrees with the exact rational at every size tested.

Rounding at the reporting boundary. Deposited p values are rounded to four decimals.
Survivor counts were recomputed at two, three, four and six decimals. The
unrestricted arm and the structure-level run return the same count at every
precision. The host-restricted arm returns four at two decimals and five at three or
more, which is the same marginality recorded as D96 reaching the reporting boundary
from the other side.

Dtype. The ESM-2 forward pass runs in torch.float32 by the determinism settings in
score_esm.py, and the per-residue scores are deposited as JSON decimals read back at
float64. The window mean is formed at float64. No narrow accumulator was found in
any path ending in a comparison.

Cross-language. Not re-demonstrated in this pass: the machine used has no Rscript, so
the R arm of run_verification.sh did not execute. The deposited R outputs are
unchanged and their agreement was established earlier.

## D99 A deposited result file was overwritten during the audit, and what that showed

While timing the pooled arm to cost a possible rerun, pooled_host_control.py was run
at PERM_POOLED=20000 in the working tree rather than on a scratch copy. The script
writes results/pooled_host_control.json in place, so the deposited 200,000 permutation
result was replaced by a 20,000 permutation one. The restore from the backup then
failed once with "Resource deadlock avoided" on this filesystem before succeeding.

The file has been restored and its SHA-256 verified against MANIFEST.sha256, which
had been sealed before the run: f9c11e8ece1a72764fd738bc. The full manifest check
returns 2067 files, 0 changed, 0 missing. Nothing else was touched. The error was
mine and is recorded rather than removed, and a timing run belongs on a copy outside
the deposit.

What the accident showed is worth keeping. At 20,000 permutations the host-restricted
arm returned four of eight survivors with a smallest adjusted value of 0.0148, against
five of eight and 0.0162 at 200,000. That is the flip predicted in D96, observed
directly rather than inferred: at 20,000 permutations the standard error on the
marginal raw value is 0.00078, so the threshold lies about 0.26 standard errors away
and a flip is close to even odds. The two runs do not disagree. They are two draws
from the same distribution, and the count is what moves between them.

A second point follows for the reported digits rather than the verdict. The manuscript
reports the smallest adjusted value in this arm as 0.0162. Its raw value is 0.0020
with a Holm multiplier of eight, so its 95 percent Monte Carlo half width is about
0.0016. The fourth decimal of that figure is noise and the third is uncertain. D41
raised central_claim_controls.py to 1,000,000 permutations for exactly this reason;
pooled_host_control.py was left at 200,000 and the same reasoning was never applied
to it. Reporting it as 0.016 with its half width, or raising the count, would both be
honest; reporting four decimals as they stand is not.

## D100 Both pooled arms recomputed at 5,000,000 permutations, and the count held

D96 recorded that the fifth survivor of the host-restricted arm sat 0.81 standard
errors from the threshold at 200,000 permutations, so a reseed returned four rather
than five with probability 0.209. Both arms were recomputed at 5,000,000 under the
same seed.

The count held. The host-restricted arm returns five of eight with a smallest
adjusted value of 0.0160, and the marginal configuration, ESM-2 t33 w15 mean, now
sits 10.27 standard errors from the threshold with a flip probability of 0.00000.
The unrestricted arm returns six of eight with a smallest adjusted value of 0.0011.
Every decision in both arms is now stable; the closest in the unrestricted arm is
103 standard errors from its threshold.

Three reported values changed and are updated throughout the manuscript, the cover
letter and the README: the host-restricted smallest from 0.0162 to 0.0160, the
unrestricted smallest from 0.0012 to 0.0011, and the permutation count from 200,000
to 5,000,000. One agreement improved. The unrestricted arm now returns 0.0011,
which is exactly what the structure-level route returns at 1,000,000 permutations,
so the Discussion states that the two routes agree to four decimal places rather
than only to their Monte Carlo resolution. That strengthens D95.

Two script defects were found in the course of this. pooled_host_control.py never
recorded its seed: the output dictionary wrote only permutations and protein. The
seed is not set in that script either, it is inherited from central_claim_controls
as a default bound at import time, so a first attempt to record it referenced an
undefined name and would have failed at run time. The script now records ccc.SEED,
which is the value actually in force, and a dry run confirmed it writes seed 42.

Second, estimator_pooled_arm.py reads the same PERM_POOLED environment variable and
its deposited 0.0490 was the identical marginal configuration at 200,000
permutations. Recomputing only the primary arm would not have fixed D96; it would
have moved it into the masked-estimator sentence of section 2.5. Both scripts now
default to 5,000,000 and both were recomputed. The masked-estimator comparison now
reads 0.0482 against 0.0194, with the smallest adjusted value 0.0160 in both arms.
The class medians, 0.6863 and 0.7255, are deterministic and did not move.

## D101 Every number in the manuscript traced to a deposited source

A checker was written and deposited as verify_manuscript_numbers.py. It extracts
every numeric token from the manuscript body, excludes structural numbers by
pattern and lists the exclusions, and requires each remaining value to match a
numeric leaf in the deposit at the precision the manuscript prints.

The first run reported ninety untraced numbers. Most were defects in the checker
rather than in the manuscript: it failed to cut the reference list, so journal
volumes and page ranges were treated as results; it split SHA-256 digests and
UniProt accessions into fragments; and it pooled only results, so values held in
esm_arm and at the deposit root could never match. It also skipped unparseable
files silently, which mattered because one file was being rewritten by the rerun at
the time. Each of those was fixed and the fixes are in the deposited script.

Fifteen numbers survived and each was resolved individually.

Exact arithmetic on deposited values, verified by recomputation: the two area
changes 0.0746 and 0.0766; the discordant pair counts 1,296 and 1,998, which are 27
times 48 and 27 times 74; and the parameter-count errors 6.094, 4.282 and 1.240
percent against the names 8M, 35M and 150M.

Deposited leaves the checker could not see: 0.980722 and 0.992057 in
measles_consensus.json, which sits at the deposit root; and 156, which is recorded
in this register rather than in a result file.

Recomputed from the deposited arrays: the median probabilities 0.6481 to 0.8489
unmasked and 0.0580 to 0.1651 masked both reproduce exactly.

One real defect. The same sentence reported the inflation as 1.5421 to 2.4011 nats.
That range is the mean of the per-position differences in log probability. It is not
the difference of the two medians reported beside it, which is 1.6373 to 2.4161. All
three numbers are correct, but the sentence read as one statistic throughout, so a
reader recomputing the inflation from the medians printed next to it would have
found an apparent error. The sentence now names the statistic. No value changed.

One number is external by design: the measles incidence and mortality figures are
cited from the reference given beside them and are not deposit quantities.

## D102 The pretraining-exposure claim overstated what was measured, and is corrected

D94 added a statement to section 2.7 that the ESM-2 arm scores proteins present in
the pretraining corpus. As first written it said that "both scored proteins are
long-standing UniProt entries: hemagglutinin P08362 and fusion glycoprotein F0
P69353". That was checked at the level of the family and asserted at the level of
the sequence, and at the level of the sequence it is wrong.

The sequences actually scored are the project consensus sequences built from the
retrieved haplotype records. They are not UniProt records. Measured against the
reviewed entries and deposited in results/consensus_vs_uniprot.json with its
script: hemagglutinin differs from P08362 at 15 of 617 positions, 97.57 percent
identity, and fusion protein differs from P69353 at 4 of 550, 99.27 percent. The
substitutions are listed in that file.

The claim survives in a more precise and stronger form, because the comparison that
matters is at the window unit rather than the whole sequence. Of the 603 scored
fifteen-mer windows on hemagglutinin, 440 are byte-identical to the corresponding
window of P08362, and 495 of 536 on fusion protein, so 72.97 and 92.35 percent of
scored windows appear verbatim in a reviewed record created on 1 August 1988. The
consensus sequences also sit well inside the identity threshold at which UniRef90
clusters, so they fall in the clusters of those entries, which hold 604 and 152
members.

Section 2.7 now states the identity figures and the window counts rather than
asserting that the scored proteins are the entries. What remains unmeasurable from
this deposit is unchanged and still stated: which sequences entered the training
release of any given checkpoint.

Found by running the check that the handling-editor rehearsal of 29 December had
listed under what was not checked. The rehearsal said the claim rested on the
published description of the corpus rather than on a check performed here, and that
was the right caveat to have written, because the check changed the claim.

results/consensus_vs_uniprot.json is deterministic given the embedded UniProt
sequences and is regenerated by the runner, so it is not a sixth recorded
observation; the embedded sequences carry their retrieval date for the same reason
the cached service responses do.

## D103 The permutation arm audited line by line and reproduced from the raw labels

The handling-editor rehearsal of 29 December recorded, under what was not checked,
that the primary estimate had been reproduced from the deposited result file rather
than recomputed from the raw labels, and that the permutation code had not been read
line by line. Both were done on 30 December. Nothing was found wrong.

Reading. The midrank fast path implements the Mann-Whitney identity: with midranks
assigned to tied scores, area equals one minus U over the pair count, which is what
base minus the sum of positive midranks over npair computes. The orientation is
correct for percentile rank, where a lower value means a better binder, and matches
the pairwise form that counts a positive scoring below a negative. The stratified
draw resamples which members of each class are labeled positive while holding the
positive count of that class fixed, which is the stated design. The p value adds one
to numerator and denominator, so it cannot be zero. The two-sided criterion compares
absolute deviation from one half. Draws are shared across configurations, which makes
the p values dependent; Holm is valid under arbitrary dependence, so the correction
is not invalidated by the sharing. The tolerance in that comparison was separately
audited and recorded as D98.

Recomputation. An implementation was written from the Methods description rather
than by calling the project's functions, with its own label build from
assays_tcell.json, assays_bcell.json and assays_mhc.json, a brute-force pairwise area
with no midrank path, a stratified permutation on numpy's PCG64 rather than Python's
Mersenne Twister, and its own Holm.

It reproduces the label set exactly: 69 positive, 48 negative and 79 mixed windows,
and the same evaluable classes, 1, 3, 6, 8, 11 and 13. It reproduces all eight class
medians exactly at six decimal places. At 500,000 draws under a different generator
every raw p value lies inside the combined Monte Carlo band of the two runs, the
survivor count is five against the deposited five, and the smallest adjusted value is
0.0163 against the deposited 0.0160, a difference consistent with 500,000 draws
against 5,000,000.

The primary estimate is therefore independent of the fast path, of the generator and
of the deposited intermediate files.

## D104. The submission build used eight of the template's thirty-nine MDPI styles

Found 30 December 2026, when the journal template was audited against the built
document for the first time. Every earlier build had been checked for OOXML validity
and for content, never for whether it used the styles the template defines.

The template defines seventy-four styles, thirty-nine of them MDPI styles, all in
Palatino Linotype. The build mapped five pandoc styles onto MDPI equivalents and left
everything else as pandoc emitted it. Eleven classes of element therefore carried a
style the template does not prescribe for them:

| Element | Style it carried | Style the template prescribes |
|---|---|---|
| Article type line | absent | MDPI11articletype |
| Author list | MDPI32textnoindent | MDPI13authornames |
| Affiliations, nine of them | Compact | MDPI16affiliation |
| Equal-contribution and correspondence line | MDPI32textnoindent | MDPI16affiliation |
| Abstract label and abstract | MDPI21heading1, MDPI32textnoindent | MDPI17abstract, bold label |
| Keywords | MDPI31text | MDPI18keywords |
| Rule under the keywords | absent | MDPI19line |
| Figure images, eight of them | MDPI31text | MDPI52figure |
| Table cell paragraphs, 374 of them | Compact | MDPI42tablebody |
| Back matter declarations, eight of them | MDPI31text | MDPI62backmatter |
| Reference entries, thirty-four of them | no style at all | MDPI81references |

Compact is pandoc's own style and is not an MDPI style. 383 paragraphs carried it.

Repaired by rewriting the style pass in build_ijms.py against the structure the
template's own document.xml prescribes, element by element, rather than against a
list of pandoc style names. The rebuilt document uses fifteen MDPI styles and no
pandoc style. Verified by extracting the text of both builds paragraph by paragraph:
563 paragraphs and 101,291 characters in each, identical. The only text added
afterwards was the single word Article, which is the template's own article-type
line. No reported value changed. The document is 42 pages against 65, because the
374 table cell paragraphs moved from pandoc's twelve point spacing to the template's
eight point table body style.

The editorial block the template carries above the affiliations, which holds Academic
Editor, Received, Revised, Accepted, Published, Citation and Copyright, was left out
on purpose. The template marks it to be added by editorial staff during production.

## D105. Two raw page breaks in the source contradicted the template

Found in the same audit. The manuscript source carried two raw OOXML blocks, each a
page break, one before the abstract and one before the introduction. They were not
in the template, which runs the article type, title, authors, affiliations, abstract,
keywords and the first heading continuously on page one. They had been added for an
earlier build that was not against this template and had survived every revision
since, because no check looked at the source for format directives.

Both were removed from the source. Page one now carries the front matter through the
start of the introduction, as the template does.

## D106. The cover letter declared no font

Found in the same audit. Its docDefaults set a size of twelve points and named no
typeface, so the rendering font was whatever the reading application defaulted to and
could differ between the editor's machine and the author's. Arial was declared
explicitly, which is the house style for correspondence and the size the file already
carried.

## D107. The supplementary file's document defaults disagreed with its Normal style

Found in the same audit. docDefaults named Calibri while the Normal style named
Palatino Linotype. Body text rendered in Palatino because the Normal style governs
it, so nothing visible was wrong, but any element that did not inherit from Normal
would have fallen back to a different typeface. docDefaults was set to Palatino
Linotype so the two agree.

## D108. The graphical abstract PNG was never written to the submission folder

Found in the same audit. The figure script wrote PNG, PDF and TIFF, and the TIFF
reached the submission folder on 30 December while the PNG did not. The journal
accepts PNG, JPEG or TIFF for a graphical abstract, so the omission would not have
blocked submission, but the delivered set was incomplete against what was reported as
delivered. The PNG was written to the folder.

## D109. The repair recorded as D106 did not take, and D106 overstated it

Found 30 December 2026 by rendering the rebuilt cover letter and looking at it,
after D106 had already been recorded as repaired.

D106 recorded that the cover letter declared no typeface and that Arial was declared
explicitly. That was true of the file patched on 30 December, whose document defaults
carried no font element at all, so inserting one worked. It was not true of the file
rebuilt from the markdown source later the same day. Pandoc's own output carries a
font element in the same run properties that points at the document theme, whose
minor and major faces are Calibri and Cambria. The repair inserted a second font
element beside it rather than replacing it, the theme reference won, and the rebuilt
letter rendered in a serif face while every automated check reported Arial, because
each check searched for the string Arial and found the one that had been inserted.

The committed file carried the defect for about twenty minutes. It was caught by
rendering the document and looking at the page, not by any check, and no check in the
suite would have caught it: a search for a declared font cannot distinguish a
declaration that governs from one that is overridden.

Repaired by removing every font element from the document default run properties and
inserting exactly one, with no theme attributes. Verified by counting the elements,
one, confirming no theme attributes remain, zero, and rendering the page again and
reading it.

D106 stands as the original finding and is wrong about its own repair having held in
the rebuilt file. This entry is the correction, and D106 is not edited to conceal it.

No reported value changed. The defect affected the cover letter only.

## D110. The deposit README understated the register by 101 entries

Found 30 December 2026 by reading the deposit as a visitor would, from the
repository root inward, rather than by any check.

The README section headed "Defects found and repaired" stated that eight defects
were recorded and that three had changed a reported value. That was true when it
was written. The register held 109 entries at submission, so the README understated
it by 101 and named a breakdown that no longer described the file beside it. The
manuscript states the correct figure, 109, in the Data Availability Statement, so
the deposit contradicted the manuscript that points at it.

No automated check covers this. The manifest verifies that README.md has not been
altered since it was sealed, which is the opposite of what was needed: it confirmed
the integrity of a stale sentence. No check compares a prose count in one deposited
file against the structure of another.

Repaired by replacing the section with the verified count and a statement of what
the register records, including that reversals are kept rather than removed. The
count was taken from the register itself: 109 unique entry identifiers, highest
D109, no gaps in D1 to D109. The three headings beginning D61 are one entry and two
addenda, not three entries, and the raw heading count of 111 reflects that.

Left open and recorded here rather than repaired: the manuscript describes each
register entry as stating whether it changed a reported value, a reported
description or neither. Only 21 of the entry blocks carry a labelled Impact field.
The remaining entries may state the same thing in prose, which has not been
established either way. Whether the manuscript's characterisation holds for all 109
entries is unverified, and a correspondence pass over the register is required
before that sentence is relied on.

No reported value changed. The defect was in the deposit's own description of
itself.

## D111. The Data Availability Statement describes a register structure this file does not have

Found 30 December 2026, before submission, while checking the deposit against the
manuscript that points at it. Not repaired in the submitted version. Scheduled for the
first revision.

The Data Availability Statement states that the register holds entries "each stating
whether it changed a reported value, a reported description or neither", and that the
register names for each entry "which reported quantity it touches". Neither holds
uniformly. Twenty-one entries carry a labelled Impact field. The rest discuss their
effect in prose where they discuss it at all, and some touch no reported quantity:
D1 was found before any number was computed, D96 argues that a reported count is
inside Monte Carlo noise without classifying its own impact, and D108 concerns a file
that was never written to the submission folder. The statement therefore describes a
schema rather than the file, which is the defect class in which a field name is taken
as evidence of what the field contains.

No reported value is affected. Nothing in the Results depends on the register's
format, and every quantity remains traceable through the table in README.md.

Not repaired in the submitted version, deliberately. That version carries the approval
of all eleven authors. Altering a sentence after approval would mean submitting a
version that no author had approved, and author approval attaching to a specific
version is a stronger requirement than the accuracy of a sentence describing the
format of a deposited file. The decision was taken by the corresponding author on
30 December 2026 with the finding in front of him.

Two repairs are available at revision and the choice is open: restate the sentence to
describe what the register records, or add the classification to every entry so that
the sentence becomes true. The second is the larger piece of work and would require
classifying entries whose effect is genuinely discursive.

## D112. Two unrelated git histories existed for one deposit, and the published one lacked the endnotes repair

Found 30 December 2026 by checking the remote before pushing, after noticing that two
working copies on the same machine named the same remote. Not found by any check.

The deposit folder was copied, with its .git directory, to a second location outside
OneDrive. The author-metadata rewrite was then applied in one copy only. A filter-branch
rewrite replaces every commit object, so the two copies ended with histories that share
no commit at all: eighteen commits on the remote, twenty in the other copy, and no merge
base. Git reported the push as having no common ancestor rather than as a divergence,
which is the only reason this surfaced before a force push discarded one of them.

The consequence was in the files rather than the history. The commit at the remote head,
titled as repairing the missing endnotes part and the dangling table style, added 108
lines to build_ijms.py and 33 to normalize_ooxml.py, but the endnotes repair itself was
written afterward and only in the second copy. The published build_ijms.py was 305 lines
with no reference to endnotes.xml, against 334 lines with nine references in the working
copy; normalize_ooxml.py was 98 lines against 149, with no reference against ten. So the
deposited build script could not produce a manuscript that Word will open, while its own
head commit said the defect was repaired.

Repaired by making the copy that tracks the remote canonical, bringing
DEFECT_REGISTER.md, README.md, build_ijms.py and normalize_ooxml.py across byte for byte,
and resealing the manifest. The second copy's history is abandoned rather than merged,
because it carries the same work under different commit objects and merging two unrelated
histories would duplicate every entry.

No reported value changed. build_ijms.py and normalize_ooxml.py build the submission
document and are in no verification path: run_verification.sh does not call either, so no
quantity in the manuscript depends on them. The defect was that the deposit published a
repair it did not contain.

## D111 addendum. The entry named the wrong section

Found 30 December 2026, while reading the Data Availability Statement in order to fill
the submission system's own copy of it.

D111 states that the Data Availability Statement describes the register as holding entries
"each stating whether it changed a reported value, a reported description or neither". It
does not. The Data Availability Statement names the repository, the runner script, the
manifest, and the five recorded observations that are verified by checksum rather than
regenerated. It makes no claim about the register's internal structure. The sentence D111
quotes stands in Methods section 4.9, Reproducibility, two implementations, and the defect
register.

The finding itself is unchanged and still stands against section 4.9. Twenty-one entries
carry a labelled Impact field and the rest do not, and the same sentence's further claim
that the register names "which reported quantity it touches" fails for entries that touch
none, D1 among them, having been found before any number was computed.

D111 is left as written rather than edited, and this addendum is the correction, which is
what D70 requires of this register: a register that records a correction without recording
its reversal is a false record.

Consequence for the submission. The Data Availability Statement is accurate as written and
can be entered into the submission system unchanged. The sentence that needs repair at
revision is in section 4.9, and the repair is smaller than D111 implied, because a Methods
sentence about the deposit's format is not a statement about where the data is.

No reported value changed.

## D112 addendum. The histories did share commits, and the claim rested on a command that could not answer

Found 30 December 2026, after a push was rejected as non-fast-forward and the same
diagnostic was run again on a different pair of branches.

D112 states that the two working copies "ended with histories that share no commit at all"
and that there was "no merge base". Both are false. The two heads share three commits, the
newest being d6ffdf8 of 26 December, and the root commit dade477b24d6 is an ancestor of
each. Twenty-three commits are reachable from the abandoned head and twenty-five from the
canonical one, with those three common to both. The histories diverged on 27 December,
which is where the author rewrite began replacing commit objects; everything committed
before that point kept its original hash and is genuinely shared.

The error has a cause worth naming as a defect class. The diagnosis used
`git merge-base --short HEAD origin/main`. There is no `--short` option on `git merge-base`,
so the command failed, its error was discarded by a redirect, and it printed nothing. An
empty result was then read as "no common ancestor", which is also what a true absence would
have printed. The failure mode of the diagnostic was indistinguishable from its negative
result, and nothing checked the exit status. A check whose breakage looks exactly like its
finding is not a check.

What D112 establishes independently is unaffected and still stands: the two copies had
diverged, a push from the second would have been rejected, the published build scripts
lacked the endnotes repair that the head commit's title claimed, and the line and file
counts given there were measured by commands that did run. Only the characterisation of the
histories as unrelated is withdrawn.

The remedy taken at the time was also correct for the wrong reason. Making the copy that
tracked the remote canonical and bringing four files across by hand was sound, but a rebase
onto the shared base would have preserved both lineages and was available. The abandoned
history is kept at deposit/_abandoned-git-history-see-D112 and nothing in it is lost.

D112 is left as written and this addendum is the correction, as D70 requires.

No reported value changed.
