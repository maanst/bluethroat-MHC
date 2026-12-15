# Synteny and coverage plotting data

Compact chromosome 35 inputs are included in `final_data/` for the default plot mode:

- `bLusSve1.1.hap[12].SUPER_35.fa` and `.fai`: chromosome 35 slices extracted from each assembly with `samtools faidx`.
- `bLusSve1.1.hap1_to_bLusSve1.1.hap2.SUPER_35.paf`: alignments where both query and target are `SUPER_35`.
- `coverage.SUPER_35.bedgraph` (HiFi) and `coverage_ont.SUPER_35.bedgraph`: chromosome 35 coverage rows.
- Gene and domain overlays use `hap[12]_overlap_genes.gff3`, `flanking_genes.csv`, and `new_hap[12]_pfam_sel.gff3`.

`09_plot_hap_synteny_coverage.r` supports two modes. `MHC_PLOT_DATA=compact` (default) uses the included chromosome 35 inputs. `MHC_PLOT_DATA=full` uses full-genome PAF and coverage files from Zenodo’s `genome_alignment_and_coverage.zip`; extract them into `final_data/`. This mode also requires both full assembly FASTAs from Zenodo, decompressed into `final_data/` and indexed with `samtools faidx`.

Run the full-input plot from the repository root:

```sh
MHC_PLOT_DATA=full Rscript 09_plot_hap_synteny_coverage.r
```
