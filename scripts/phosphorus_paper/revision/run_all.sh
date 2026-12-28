#!/bin/bash
# Rerun of the omics figures of the phosphorus paper (draft v15). ROOT = working copy of this repository with a filled data/ folder.
# - data/slim_to_plot.csv is the curated GO term list;
# - data/ holds PSU-PHO22_ms_order.csv (lipid injection order), selected_DEGs_curated_locus_label_2.csv, senesence_hubs_ojeda2026.tab
#   and photosynthesis_expression_index_genes_ojeda2026.txt (gene labels: see builders_and_checks/merge_labels.R);
# - figures are assembled in the common style (figures/assemble_figures_styled.R).
# Usage: run_all.sh <ROOT> <scripts/phosphorus_paper/revision dir> <LION app data dir> <LION DB.sqlite> <out dir>
set -u
ROOT=$1; FR=$2; LION_DATA=$3; LION_DB=$4; OUT=$5
export LANG=C.UTF-8 LC_ALL=C.UTF-8
cd "$ROOT" || exit 1
mkdir -p logs reports results/phosphorus_paper/intermediate results/phosphorus_paper/figures results/phosphorus_paper/tables "$OUT"
render() {
  Rscript -e "rmarkdown::render('scripts/phosphorus_paper/$1.Rmd', output_dir = 'reports', envir = new.env(), quiet = TRUE)" > logs/$1.log 2>&1
  local s=$?; echo "EXIT $s" >> logs/$1.log; echo "$(date +%H:%M:%S) $1 EXIT $s"
  [ $s -eq 0 ] || exit $s
}
step() { echo "$(date +%H:%M:%S) $1"; shift; "$@" > logs/step_$$.tmp 2>&1; local s=$?; cat logs/step_$$.tmp >> logs/steps.log; rm -f logs/step_$$.tmp; [ $s -eq 0 ] || { echo "FAILED"; exit $s; }; }
: > logs/steps.log
render differential_expression_leaf_treatment_model            # 1. expression model (labels from the curated file)
render GO_Enrichment_Analysis_of_DEGs                          # 3. GO (Fig 4A with the curated term list, S6)
render KEGG_Pathway_Enrichment_Analysis_of_DEGs                # 4. KEGG (Fig 4B)
render PSU2022_make_transcription_indices                      # 5. gene set indices (Fig 5)
render Lipid_differential_abundance                            # 6. lipid model with injection order (Fig 3, S7, S8, S9)
step "LION local" Rscript "$FR/builders_and_checks/lion_enrichment_local.R" "$LION_DATA/20190704 LION_association.txt" "$LION_DB" model \
  results/phosphorus_paper/intermediate/lipid_effects_all_rerun.csv data/LION-enrichment_LowPVSHighP.csv \
  results/phosphorus_paper/intermediate/LION_lipids_and_ranks.csv   # 7. lipid enrichment table
render LION_Lipid_Enrichment_Analysis                          # 8. LION plot (Fig 4C)
render volcano_plot_analysis                                   # 9. volcano and MDS panels (Fig 3)
render Annotation_assembly                                     # 10. Fig 4
step "assemble figures" Rscript "$FR/figures/assemble_figures_styled.R" "$ROOT" "$OUT"   # 11. styled figures
echo "$(date +%H:%M:%S) notebooks done"
