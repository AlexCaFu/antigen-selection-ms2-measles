# Superseded figure code

These four scripts drew the figures of an earlier figure set. Every figure in
the manuscript is now drawn by `figures/src/make_figures.py`, which produces all
eight panels from the deposited result files. The scripts here produce nothing
in the current pipeline and are not called by `run_verification.sh`.

They are retained because `DEFECT_REGISTER.md` cites `fig5.py` and `fig34.py` by
name when recording what was checked against them. Deleting them would leave
that entry pointing at nothing.

Do not run them. They read result fields that later repairs renamed.
