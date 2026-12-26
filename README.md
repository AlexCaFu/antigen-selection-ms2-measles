# Learned epitope prediction on measles haemagglutinin and fusion protein: specification-grid analysis

Analysis deposit for manuscript two of a three-manuscript sequence on the
reproducibility of computational antigen selection. It contains the data, the
cached prediction responses, two independent implementations, every result file,
the defect register and a manifest.

This work concerns selection procedures and methodology. It identifies no
vaccine candidate and makes no claim that any peptide is immunogenic, protective
or safe. Existing measles vaccines remain the established intervention, and
measles resurgence reflects gaps in immunisation coverage rather than vaccine
failure. No computational platform addresses coverage.

## Reproducing every reported quantity

```
sh run_verification.sh
```

Requires base R and Python 3 and no installed packages. The script checks the
manifest over the inputs and code, runs the Python reference implementation, the
external validity arm and the seed sweep, runs the base R reimplementation, and
then compares the two implementations and reports the verdict.

Expected result: 76 deterministic quantities compared between implementations
with no disagreement, and 28 bootstrap interval bounds whose deviation between
implementations lies within the seed to seed envelope.

## Layout

- `decomposition.py` reference implementation of the specification grid
- `R/verify_all.R` independent reimplementation in base R, written from the
  specification rather than transcribed, loading no package
- `retrieve_mhci.py`, `retrieve_mhcii.py`, `retrieve_sampled_mhci.py`,
  `retrieve_sampled_mhcii.py` determinant-keyed, resumable retrieval from the
  IEDB tools interface
- `esm_arm/score_esm.py` ESM-2 scoring with pinned checkpoint revisions and
  fixed thread counts
- `iedb_epitopes/` retrieval of curated experimental records, label
  construction, external validity, seed stability, version probe, label summary
- `cache/`, `cache2/` cached prediction responses, each carrying its request
  time, HTTP status, elapsed time, response body and the digest of the input
  sequence
- `cache_discarded_D1/` 54 malformed responses retained as evidence for defect
  D1. Deliberately excluded from `MANIFEST.sha256`, because they are not inputs
  to any computation
- `results/` every reported quantity
- `figures/` the five figures and their source scripts
- `DEFECT_REGISTER.md` every defect found, including those that changed no
  reported value
- `MANIFEST.sha256` digests of all inputs and code. Files written by
  `run_verification.sh` are excluded by design and are listed in that script

## Defects found and repaired

Eight defects are recorded. Three changed a reported value: a row-ordering
error found only by the second implementation, a set of allele vocabulary counts
that were each two too high, and a training-overlap label breakdown whose own
figures did not sum to their stated totals. The register records the five that
changed nothing as well.
