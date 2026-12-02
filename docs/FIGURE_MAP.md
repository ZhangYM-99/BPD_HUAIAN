# Figure to analysis map

| Figure | Evidence | Analysis folders |
|---|---|---|
| 1, S2 | Multicohort phenotype and robustness | 01_bulk_phenotype, 07_cross_omics |
| 2, S3–S4 | Full-atlas and epithelial Scissor | 02_scissor |
| 3, S5 | Epithelial states, trajectories, regulation | 03_single_cell, 04_trajectory_regulation, 05_communication |
| 4, S6 | Myeloid states and communication | 03_single_cell, 04_trajectory_regulation, 05_communication |
| 5, S7 | Fibroblast remodeling and communication | 03_single_cell, 04_trajectory_regulation, 05_communication |
| 6, S8 | Mouse niches, spatial programs, target MCNs | 06_spatial |
| 7 | Human spatial sections and measured genes | 06_spatial, 08_virtual_perturbation |
| 8, S10–S11 | Cross-platform candidates and virtual perturbation | 07_cross_omics, 08_virtual_perturbation |
| S1 | Annotation and input review | 03_single_cell, 02_scissor |
| S9 | Huaian directional comparison with public references | 03_single_cell, 04_trajectory_regulation, 05_communication, 02_scissor/historical |
| S12–S13 | Corrected 100 ns diagnostics and conformational landscapes | 09_structure_md |

All panels are assembled by `analysis/10_figures/revision_figures.py` and its final-layout wrapper `polish_figure_layout.py`. `build_submission_figures.py` supplies shared functions; its older standalone figure set is not the final manuscript set. The panel index contains the exact A–J identities and conclusions. Figure 6F displays the 14 largest absolute high-fraction differences; FDR must remain based on the full analysis family.
