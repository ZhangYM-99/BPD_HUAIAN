# Refactoring record

The 64 retained scripts were selected from the current manuscript, preceding spatial/candidate study and single-cell study. Input paths were relocated to documented project-relative roots. Python compact statements were expanded through syntax-tree-preserving rewriting; R statements and brace blocks were expanded locally. Existing scientific comments were retained. These are readability changes, not new biological analyses.

Three new spatial modules provide explicit command-line paths and separate concerns. `run_nichescope.py` isolates preparation, gene ranking, primary/fallback fitting, metadata matching, sample burden and export. `spatial_statistics.py` provides shared BH correction and exact stratified inference. `retest_spatial_tables.py` applies the current statistical convention consistently across niches, programs and MCNs. Early validation replaces deeply nested fallback or missing-data behavior. No component is manufactured to meet an assumed count.

The numbered NicheScope fit scripts are retained because they document the original fitting jobs, including their random-state boundaries. Their historical P values are superseded by corrected inference. A new sequential five-target run is not claimed to reproduce archived CCA components bit for bit. The new runner exports the coefficients, scores and burden needed for follow-up; optional legacy pickles/top-gene reports remain available through archived code.

No full historical package lock was available. No invented environment lock, author list, license, GitHub repository or paper DOI is supplied. R formatting has not been validated with a native R interpreter. Heavy biological models were not rerun. See VALIDATION.json for numerical checks actually completed.
