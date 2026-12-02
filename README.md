# Multicohort single-cell and spatial analysis of BPD

Analysis code accompanying the study of stress-primed alveolar states, macrophage activation, and spatial microenvironments in bronchopulmonary dysplasia (BPD).

The biological workflow connects a multicohort bulk phenotype to single-cell states, then interprets those states using composition-defined niches, spatial programs, and target-cell-centered multicellular neighborhoods (MCNs). Cross-species and cross-platform evidence informs candidate prioritization and virtual perturbation.

## What is included

- Six-study / eight-contrast bulk preprocessing and phenotype auditing.
- Full P14 and epithelial Scissor analysis, annotation, trajectories, TF activity, and CellChat.
- Mouse and human spatial analysis, NicheScope fitting, and corrected sample-level inference.
- Cross-omics candidate analysis, virtual knockout, docking, and 100 ns trajectory processing.
- Original plotting functions, final portrait layout, and an index of all 182 panels across Figures 1–8 and S1–S13.

No private single-cell objects, credentials, SSH utilities, raw sequencing data, or computed figure files are included. This is a local code release prepared for review; it has not been published to GitHub. Author identities, repository URL, citation DOI and a redistribution license must be supplied by the authors. No license is inferred for third-party dependencies.

## Repository layout

```text
analysis/
  01_bulk_phenotype/       bulk harmonization, label audit, supporting deconvolution
  02_scissor/             current multicohort model; historical workflows separated
  03_single_cell/         integration and reviewed lineage annotations
  04_trajectory_regulation/ Slingshot and TF activity
  05_communication/       CellChat
  06_spatial/             niches, programs, tissue domains, NicheScope and statistics
  07_cross_omics/         cross-species candidate evidence
  08_virtual_perturbation/ candidate expression and scTenifoldKnk
  09_structure_md/        docking and corrected trajectory analysis
  10_figures/             panel generation and final layout
config/path_layout.json  portable locations for existing inputs
docs/WORKFLOW.md         stage order, commands, dependencies and version decisions
docs/FIGURE_MAP.md       figures mapped to analysis folders
docs/figure_panel_index.csv  panel-level scientific descriptions
docs/code_inventory.csv provenance of the 64 retained scripts
tests/                  lightweight statistical checks
```

## Start here

Run commands from the repository root. Begin with the dependency-free tests:

```bash
python -m unittest discover -s tests -v
```

To reproduce the revised MCN inference from existing sample tables:

```bash
python analysis/06_spatial/spatial_statistics.py \
  --input-dir /path/to/retested_tables \
  --output results/spatial/all_MCN_statistics.csv
```

This command requires only Python's standard library. The directory must contain all five target-cell burden tables to reproduce the manuscript-wide FDR family. It writes a new result and does not modify the source tables.

For a fresh NicheScope fit, use its original compatible environment and make `niche_detection` importable:

```bash
python analysis/06_spatial/run_nichescope.py \
  --input /path/to/ST_12samples_deconvolved_niches_stress.h5ad \
  --output results/nichescope
```

The readable runner separates preparation, fitting, cell metadata matching, sample summarization, coefficient export and inference. It is a refactor for future execution, not a claim that every heavy model has been rerun in this release. Running all five targets sequentially may consume random numbers differently from the original two separate fitting jobs; use the archived coefficients to reproduce the published component identities exactly.

## Data and environments

The primary bulk accessions are GSE97804, GSE145912, GSE162853, GSE206087, GSE228125 and GSE255744. The human spatial subset comes from GSE297945. The Huaian data are not bundled and retain their original analysis.

Retained scripts expect the existing processed project hierarchy. Personal absolute path prefixes were relocated to `data/task`, `data/spatial_project`, `data/single_cell_project` and `data/server`; see `config/path_layout.json`. These directories may be symlinks to your data. This repository does not automatically reconstruct the original objects from FASTQ files. Update installation-specific NicheScope/R library paths before using retained fitting scripts. The new spatial entry points accept explicit paths instead.

The original workflow spans R/Seurat and Python/NicheScope/MD environments. Do not assume one universal environment. `docs/WORKFLOW.md` lists stage dependencies. Exact complete historical package locks were unavailable; a fabricated lockfile is deliberately not supplied. Record `sessionInfo()`, `pip freeze`, NicheScope revision, GROMACS version and hardware with each new run.

## Scientific conventions

- Full atlas: 72,109 cells; epithelial model: 14,752 cells. Models are separately fitted.
- Mouse spatial comparison: 6 Air and 5 Hyperoxia sample IDs after excluding gxz12.
- Preserve the sample/animal distinction: the exported tables contain `sample_id`; confirm the animal-to-section map before treating sections as independent animals.
- AT2 and alveolar macrophage MCNs have six archived components; Mono/Macro has five. Component numbers are model-specific.
- MCN high fraction uses `score >= pooled Air q90`. Zero thresholds and ties can yield high fractions near one.
- Corrected exact tests use the same pooled mean difference for observed and permuted labels, with sex-stratified allocations. FDR is calculated within target × metric and across targets within each metric.
- Some retained spatial fitting scripts contain superseded statistical summaries. Use `spatial_statistics.py` for current MCN inference; do not cite historical P values.
- Human targeted-panel absence is not zero expression. FTH1 is not directly measured in the retained human Xenium panel.
- Virtual OE is a sign-reversed KO approximation; MD trajectories do not establish therapeutic efficacy.

## Validation and reproducibility status

Python files were syntax-checked. Refactored MCN tests were compared with all 58 archived target/component/metric results, including both FDR columns. See `docs/VALIDATION.json` for actual checks. Full Scissor, CellChat, NicheScope, docking and MD runs were not repeated merely to reorganize the code. R files were expanded locally without intentionally changing analysis expressions; a native R parse/package execution check remains outstanding.

Retained Python scripts were expanded from compact statements with AST equivalence checks before path/documentation adjustments. Original explanatory comments are preserved at the top where syntax-based formatting moved them. The clean spatial modules have inline explanations at the relevant computations. Historical code is retained for traceability, not presented as a newly validated end-to-end pipeline.
