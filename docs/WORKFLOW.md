# Workflow and execution notes

Commands below assume the repository root as the working directory. Inspect each script's input section before a heavy run. Retained scripts preserve study-specific filenames and labels. No command downloads in-house data.

## 1 Bulk phenotype

`01_bulk_phenotype/prepare_multicohort_bulk.R` reads deposited cohort expression/phenotype files, harmonizes 12,334 common genes and saves the 94-sample object. Audit metadata first with the retained audit scripts. `validate_multicohort_bulk.R` performs leave-one-contrast-out robustness; it is not a fully independent held-out-study clinical classifier. Preserve corrected GSE228125 internal WT_HO/WT_NO labels.

Dependencies: R, data.table, edgeR, limma, sva, AnnotationDbi, org.Mm.eg.db, openxlsx, ggplot2, patchwork. Supporting deconvolution uses its original signature inputs.

## 2 Scissor

```bash
Rscript analysis/02_scissor/run_multicohort_scissor.R full
Rscript analysis/02_scissor/run_multicohort_scissor.R epithelial
```

Requires the harmonized RDS, reviewed full P14 object and refined epithelial object. The scripts keep Harmony dimensions, graph construction, binary phenotype, alpha grid and selection accounting. Comparison and KL26 sensitivity scripts use the saved outputs. The `historical` subfolder contains the earlier single-cohort workflow and unchanged Huaian provenance; do not substitute it for the current public P14 model.

Dependencies: Seurat, Scissor, Matrix, data.table, ggplot2, patchwork.

## 3 Single-cell states, trajectories and regulation

The integration and annotation scripts are study-specific stages, not an interchangeable list to run alphabetically. Follow input/output object names: integration → reviewed reference annotations → P14 filtering → lineage refinement. Epithelial v3 and fine fibroblast refinements supply downstream labels. `patch_epithelium_5class.R` defines the reviewed five-class view; keep its fine labels available for Scissor comparison.

Folders 04 and 05 operate on those prepared objects. Use `trajectory_slingshot_p14_huaian.R` and `trajectory_finefib_validation.R` for trajectories; corresponding TF scripts produce activity/enrichment tables. CellChat scripts retain original group contrasts and sampling limits. `cellchat_single_spec.R` is a focused runner; avoid accidentally rerunning both full and single-spec jobs on the same output directory.

Dependencies include Seurat/Harmony, SingleCellExperiment, Slingshot, decoupleR and its TF-target resource, CellChat/future, enrichment packages used in each script. Resource versions should be recorded with the run.

## 4 Spatial analysis

The input H5AD is already deconvolved and annotated; the raw Xenium segmentation/deconvolution pipeline is not reconstructed by this code release. `analyze_existing_annotations.py` summarizes existing annotations. `12_multizone_programs.py` scores programs using in-panel genes. `16_full_coverage_spatial_zones.py` and `17_relabel_full_coverage_zones.py` build/label hybrid domains. Composition niches and hybrid domains are different quantities.

For NicheScope use the new `run_nichescope.py` entry point described in README. It preserves original fitting parameters and fallback settings, checks sample IDs and separates fit/export/inference. The archived 20/20b scripts record the two original jobs; their old permutation summaries are superseded. The 10-series script includes the pre-exclusion model and is not the source of current inferential P values.

`spatial_statistics.py` is the corrected inference implementation. It enumerates sex-stratified allocations, preserves pooled means, and adjusts within target × metric and globally within metric. Use all five target tables together. Statistical equivalence has been checked against the archived 58 comparisons. If applying this to a different design, review both sample independence and the multiple-testing families.

Dependencies for fitting: the original compatible NicheScope source/R bridge, scanpy, anndata, numpy, pandas, scipy, statsmodels and NicheScope's R packages. The fitting source was located in a Python 3.9 environment; this is provenance, not a universal version guarantee. Set PYTHONPATH and R_LIBS_USER to your installation, not a personal server path. The statistics module needs no third-party packages.

## 5 Cross-omics and perturbation

`07_cross_omics/run_cross_omics_analysis.R` integrates its public study inputs. In folder 08, run the numbered candidate atlas, spatial atlas, scTenifoldKnk and integrated TF scripts in their intended order after preparing their referenced objects. Preserve tissue and platform identity. Human Xenium supports only measured genes. The virtual OE interpretation is an approximation, not a separately fitted dose-response model.

Dependencies include the R transcriptomic/enrichment stack, scTenifoldKnk, Python spatial/plotting libraries and the original candidate tables. Public download scripts have not been run as part of code organization.

## 6 Structure and molecular dynamics

Folder 09 retains ligand/receptor preparation, docking, trajectory analysis, periodic-boundary reconstruction, index correction, residue remapping and final summaries. Numbered scripts document their original progression. The final chain includes `15_correct_analysis_index.py`, `md_pbc_utils.py`, `08_analyze_md.py`, `17_fix_fth1_hotspot_numbering.py` and `18_finalize_consistent_summary.py`. The 100 ns rich-figure script consumes the corrected outputs. Old 5 ns figure code and resource-management shell scripts are excluded.

The actual simulation environment and existing topologies/trajectories must be supplied. This release does not provide a turnkey GROMACS production launcher or reconstruct missing molecular structures. Dependencies include GROMACS and the original docking/ligand tools, MDAnalysis, numpy/pandas and plotting libraries. Preserve force-field/charge choices from the archived simulation records; do not infer them from a plot.

## 7 Final figures

```bash
python analysis/10_figures/revision_figures.py
python analysis/10_figures/polish_figure_layout.py
```

The first command populates the entire source manifest and panel set; the second applies final layout adjustments. A figure name may be supplied to limit rendering after initialization, e.g. `Figure06`. Supply all existing source tables at the relocated paths before plotting. Both scripts retain the original output hierarchy beneath `data/task/outputs` to preserve their relative dependencies; inspect that location for results. Fonts default to Arial and may require installation or an explicitly documented replacement.

Dependencies: numpy, pandas, scipy, matplotlib, seaborn, Pillow and PyMuPDF. Final outputs include individual PDF/PNG panels and assembled PDF/PNG/TIFF files. They are not included in Git.

## Validation limits

No expensive biological model was rerun during organization. Python syntax and numerical statistics have been checked; R native parsing/execution remains unverified in the current local environment. An attempted remote-only formatting check was rejected by automatic approval review because it would transmit source code; no remote formatting result is claimed. Future maintainers should parse all R files locally and validate representative runs before a release tag. Corrected entry points are not byte-identical to the historical fitting jobs.


### Retest all three spatial evidence layers

```bash
python analysis/06_spatial/retest_spatial_tables.py \
  --tables /path/to/corrected_tables \
  --program-burden /path/to/sample_program_burden.csv \
  --output results/spatial/retested_tables
```

This runner validates observed effects against the archived summaries and replaces P/FDR values for niches, spatial programs and MCNs with the corrected implementation. It requires a different output directory and does not overwrite the inputs. The resulting inference was checked against the manuscript's retested tables.
