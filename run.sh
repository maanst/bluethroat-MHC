#!/usr/bin/env bash
set -euo pipefail

# Run from the repository root. Step 00 is intentionally run separately.
# The full workflow reads Zenodo-named published annotations; it does not overwrite them.
mode="${1:-compact}"
plot_mode="${MHC_PLOT_DATA:-compact}"

mkdir -p temp final_data sequence_comparisons/cds_segments sequence_comparisons/msa sequence_comparisons/nwk manuscript_plots

case "$mode" in
  compact)
    # Reproduce comparisons and figures from the included compact intermediates.
    Rscript 02_align_and_make_NJ_tree.R
    Rscript 03_evaluate_fulllength_MHC_sequences.r
    Rscript 05_extract_alleles.R
    Rscript 07_align_and_tree_decipher.R
    Rscript 06_allele_bp_diffs.R
    Rscript 08_plot_MHCIIB_pseudophylogeny.R
    MHC_PLOT_DATA="$plot_mode" Rscript 09_plot_hap_synteny_coverage.r
    Rscript 10_exon_diffs_plot.R
    ;;
  full)
    # Start from the published assemblies and manually curated gene annotations.
    for input in \
      final_data/bLusSve1.1.hap1.fa \
      final_data/bLusSve1.1.hap2.fa \
      final_data/bLusSve1.hap1.gff \
      final_data/bLusSve1.hap2.gff; do
      if [[ ! -f "$input" ]]; then
        echo "Missing full-workflow input: $input" >&2
        exit 1
      fi
    done
    Rscript 01_extract_MHC_sequences.r
    Rscript 02_align_and_make_NJ_tree.R
    Rscript 03_evaluate_fulllength_MHC_sequences.r
    Rscript 04_score_domains.R
    Rscript 05_extract_alleles.R
    Rscript 07_align_and_tree_decipher.R
    Rscript 06_allele_bp_diffs.R
    Rscript 08_plot_MHCIIB_pseudophylogeny.R
    MHC_PLOT_DATA="$plot_mode" Rscript 09_plot_hap_synteny_coverage.r
    Rscript 10_exon_diffs_plot.R
    ;;
  *)
    echo "Usage: ./run.sh [compact|full]" >&2
    exit 2
    ;;
esac
