# Analysis: 06_spatial
# Purpose: 11 export multizone gene sets
# Status: retained. See docs/WORKFLOW.md before running.
# Execute from the repository root; data paths are documented in config/path_layout.json.

suppressPackageStartupMessages(library(msigdbr))
out <- 'data/server/BPD_HUAIAN/ST/ST_analysis/multizone_programs'
dir.create(file.path(out,'tables'),recursive=TRUE,showWarnings=FALSE)
h <- msigdbr(species='Mus musculus',category='H')
keep <- c(
  Hypoxia='HALLMARK_HYPOXIA',
  ROS='HALLMARK_REACTIVE_OXYGEN_SPECIES_PATHWAY',
  Inflammation='HALLMARK_INFLAMMATORY_RESPONSE',
  IFN_alpha='HALLMARK_INTERFERON_ALPHA_RESPONSE',
  IFN_gamma='HALLMARK_INTERFERON_GAMMA_RESPONSE',
  TNF_NFkB='HALLMARK_TNFA_SIGNALING_VIA_NFKB',
  EMT_ECM='HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION',
  Angiogenesis='HALLMARK_ANGIOGENESIS',
  UPR='HALLMARK_UNFOLDED_PROTEIN_RESPONSE',
  Apoptosis='HALLMARK_APOPTOSIS',
  Proliferation='HALLMARK_G2M_CHECKPOINT',
  Complement='HALLMARK_COMPLEMENT',
  Coagulation='HALLMARK_COAGULATION',
  IL6_STAT3='HALLMARK_IL6_JAK_STAT3_SIGNALING',
  TGF_beta='HALLMARK_TGF_BETA_SIGNALING'
)
rows <- do.call(rbind,lapply(names(keep),function(n){

    data.frame(program=n,gene=unique(h$gene_symbol[h$gs_name==keep[[n]]]),source=paste0('MSigDB:',keep[[n]]))

}))
curated <- list(
  Fibrosis=c('Col1a1','Col1a2','Col3a1','Col5a1','Col5a2','Fn1','Postn','Tnc','Ctgf','Tgfb1','Tgfb2','Lox','Loxl2','Acta2','Tagln','Pdgfra','Pdgfrb','Mmp2','Timp1','Serpine1'),
  Epithelial_injury=c('Krt8','Krt18','Krt19','Cldn4','Sfn','Lgals3','Krt17','Krt7','S100a10','Anxa1','Anxa2','Ctgf','Itgb6','Tgm2'),
  Senescence_SASP=c('Cdkn1a','Cdkn2a','Serpine1','Gdf15','Glb1','Il6','Cxcl1','Cxcl2','Ccl2','Mmp3','Mmp9','Timp1','Igfbp3','Igfbp7'),
  NRF2_antioxidant=c('Nfe2l2','Hmox1','Nqo1','Gclc','Gclm','Gsr','Txnrd1','Srxn1','Sod1','Sod2','Prdx1','Prdx4','Gpx2','Gpx4','Slc7a11','Abcc1'),
  Macrophage_activation=c('Lyz2','Csf1r','Adgre1','Cd68','Itgam','Lgals3','Spp1','Trem2','Tyrobp','C1qa','C1qb','C1qc','Il1b','Tnf','Nlrp3'),
  AT2_stress_transition=c('Sftpc','Sftpa1','Sftpa2','Abca3','Etv5','Krt8','Krt18','Cldn4','Krt19','Sfn','Lgals3','Itgb6')
)
for(n in names(curated)) rows <- rbind(rows,data.frame(program=n,gene=curated[[n]],source='curated'))
rows <- unique(rows)
write.csv(rows,file.path(out,'tables/program_gene_sets_all.csv'),row.names=FALSE,quote=FALSE)
write.csv(data.frame(program=names(keep),msigdb_name=unname(keep)),file.path(out,'tables/msigdb_program_map.csv'),row.names=FALSE,quote=FALSE)
cat('PROGRAMS',length(unique(rows$program)),'ROWS',nrow(rows),'\n')
