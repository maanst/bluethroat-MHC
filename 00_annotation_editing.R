#!/usr/bin/env Rscript

library(IRanges)
library(rtracklayer)
library(GenomicRanges)


options(stringsAsFactors = FALSE)
source("functions/edit_gff.R")
dir.create("temp", showWarnings = FALSE, recursive = TRUE)

# Paths
baseline_h1_path <- "final_data/new_annotation_bLusSve1_hap1.gff"
helixer_h1_path  <- "final_data/new_annotation_hap1_helixer.gff3"

# 1) Load
bLusSve1_gff_h1 <- import(baseline_h1_path)
helixer_gff_h1  <- import(helixer_h1_path) # '3.2.1' warning (import expects only '3')

# Remove some features from baseline
# extract some features from Helixer
# -strip them of the UTRs
# add helixer genes into baseline
# save the updated baseline gff

# --------- Drop ids ---------------
drop_ids_hap1 <- c("FUNCG00000016516","FUNCG00000016518","FUNCG00000016526", "FUNCG00000016512", "FUNCG00000013558", "FUNCG00000013559", "FUNCG00000016520")


bLusSve1_gff_h1_clean <- drop_genes(bLusSve1_gff_h1, drop_ids_hap1)



helixer_extract_ids_hap1 <- c("_SUPER_35_000109","_SUPER_35_000102",
                              "_SUPER_35_000103","_SUPER_35_000104",
                              "_SUPER_35_000064", "_SUPER_35_000065", 
                              "_SUPER_35_000066","_SUPER_35_000068",
                              "_SUPER_35_000069",
                              "_SUPER_35_000097", "_SUPER_35_000095",
                              "_SUPER_35_000096")
helixer_h1_subset <- extract_genes(helixer_gff_h1, helixer_extract_ids_hap1)
helixer_h1_subset_noutr <- helixer_h1_subset |> strip_utrs_and_rebuild_helixer()
validate_helixer_stripped(helixer_h1_subset, helixer_h1_subset_noutr)

#helixer_h1_subset_noutr |> as.data.frame() |> View()

baseline_extract_ids_hap1 <- c("FUNCG00000016526","FUNCG00000016512", "FUNCG00000013558", "FUNCG00000013559", "FUNCG00000016520") # from the non dropped hap1 baseline
baseline_h1_subset <- extract_genes(bLusSve1_gff_h1, baseline_extract_ids_hap1)


inspect_hap1 <- suppressWarnings(GenomicRanges::sort(c(baseline_h1_subset, helixer_h1_subset_noutr)))

export(inspect_hap1,
       "temp/hap1_manual_curation_subset_edit0.gff3",
       format = "gff3")

# "FUNCG00000016526" remove CDS that overlap "_SUPER_35_000097"
# After that is done, merge the remaining "FUNCG00000016526" CDSes with "_SUPER_35_000096" and "_SUPER_35_000095"


inspect_hap1_edit <- make_manual_model_from_union(
  gr = inspect_hap1,
  gene_base = "FUNCG00000016526",
  drop_overlap_with = "_SUPER_35_000097",
  merge_with = c("_SUPER_35_000096", "_SUPER_35_000095"),
  drop_genes_after = c("_SUPER_35_000096", "_SUPER_35_000095"),
  inherit_mrna_cols = NULL
)

# export(inspect_hap1_edit,
#        "temp/hap1_manual_curation_subset_edit.gff3",
#        format = "gff3")

# FUNCG00000016512 as basegene merge with _SUPER_35_000109
# these are not connected so no overlap but they belong to the same gene

inspect_hap1_edit2 <- make_manual_model_from_union(
  gr = inspect_hap1_edit,
  gene_base = "FUNCG00000016512",
  drop_overlap_with = NULL,
  merge_with = c("_SUPER_35_000109"),
  drop_genes_after = c("_SUPER_35_000109"),
  inherit_mrna_cols = NULL,
  set_cds_phase = FALSE
)

# export(inspect_hap1_edit2,
#        "temp/hap1_manual_curation_subset_edit2.gff3",
#        format = "gff3")

inspect_hap1_edit3 <- update_coord_in_parent(
  gr = inspect_hap1_edit2,
  seqname = "SUPER_35",
  parent_id = "FUNCG00000016512.manual1",   # your transcript ID (Parent of CDS/exon)
  old_coord = 2802973,
  new_coord = 2802966
)

export(inspect_hap1_edit3,
       "temp/hap1_manual_curation_subset_edit.gff3",
       format = "gff3")

# Extra cds-es, 2-4, two of them are 1 bp. 
# The others are longer but neither work by themselves or alone
inspect_hap1_edit4 <- drop_tx_cds_by_index(
  gr = inspect_hap1_edit3,
  tx_id = "_SUPER_35_000103.1",
  drop_idx = c(2, 3,4,5),
  also_drop_exon = TRUE
)

export(inspect_hap1_edit4,
       "temp/hap1_manual_curation_subset_edit4.gff3",
       format = "gff3")

inspect_hap1_edit5 <- drop_tx_cds_by_index(
  gr = inspect_hap1_edit4,
  tx_id = "FUNCM00000013558",
  drop_idx = c(2,3,5),
  also_drop_exon = TRUE
)

inspect_hap1_edit6 <- make_manual_model_from_union(
  gr = inspect_hap1_edit5,
  gene_base = "FUNCG00000013558",
  drop_overlap_with = NULL,
  merge_with = c("FUNCG00000013559"),
  drop_genes_after = c("FUNCG00000013559"),
  inherit_mrna_cols = NULL,
  set_cds_phase = TRUE 
)

export(inspect_hap1_edit6,
       "temp/hap1_manual_curation_subset_edit6.gff3",
       format = "gff3")

inspect_hap1_edit7 <- make_tx_cds_span_by_index(
  gr = inspect_hap1_edit6,
  tx_id = "FUNCG00000013558.manual1", # The transcript mne
  from_idx = 2,
  to_idx = 3,
  replace = TRUE,
  also_make_exon = TRUE,
  source_value = "manual",
  phase_value = NA_integer_ # inherited from upstream
)

export(inspect_hap1_edit7,
       "temp/hap1_manual_curation_subset_edit7.gff3",
       format = "gff3")

inspect_hap1_edit8 <- drop_short_cds_and_matching_exons(inspect_hap1_edit7, min_bp = 5)

hap1_renamed <- rename_remaining_super_genes(
  gr_super = inspect_hap1_edit8,
  gr_all = c(bLusSve1_gff_h1_clean, inspect_hap1_edit8),
  offset = 100L
)
inspect_hap1_edit9 <- hap1_renamed$gr


# class(mcols(bLusSve1_gff_h1_clean)$Parent)
# class(mcols(inspect_hap1_edit9)$Parent)
# 
# mcols(bLusSve1_gff_h1_clean)$Parent[ mcols(bLusSve1_gff_h1_clean)$type == "gene" ][1:5]
# mcols(inspect_hap1_edit9)$Parent[ mcols(inspect_hap1_edit9)$type == "gene" ][1:5]

inspect_hap1_edit10 <- fix_parent_column(inspect_hap1_edit9)

# class(mcols(inspect_hap1_edit10)$Parent)
# mcols(inspect_hap1_edit10)$Parent[mcols(inspect_hap1_edit10)$type == "gene"][1:5]

# inspect_hap1_edit10 |> as.data.frame() -> edit_df
# bLusSve1_gff_h1_clean |> as.data.frame() -> proper_df

final_hap1 <- suppressWarnings(GenomicRanges::sort(c(bLusSve1_gff_h1_clean, inspect_hap1_edit10)))

export(final_hap1,
       "final_data/bLusSve1.hap1.gff",
       format = "gff3")

# ========= HAP 2 again ================

# Paths
baseline_h2_path <- "final_data/new_annotation_bLusSve1_hap2.gff"
helixer_h2_path  <- "final_data/new_annotation_hap2_helixer.gff3"

# 1) Load
bLusSve1_gff_h2 <- import(baseline_h2_path)
helixer_gff_h2  <- import(helixer_h2_path) # '3.2.1' warning (import expects only '3')

drop_ids_hap2 <- c("FUNCG00000016434", "FUNCG00000016444", "FUNCG00000016430", "FUNCG00000013559", "FUNCG00000013560")
#drop_ids_hap2 <- c() #None, so the new manual becomes additional
bLusSve1_gff_h2_clean <- drop_genes(bLusSve1_gff_h2, drop_ids_hap2)

helixer_extract_ids_hap2 <- c("_SUPER_35_000060", "_SUPER_35_000086")

helixer_h2_subset <- extract_genes(helixer_gff_h2, helixer_extract_ids_hap2)
helixer_h2_subset_noutr <- helixer_h2_subset |> strip_utrs_and_rebuild_helixer()
validate_helixer_stripped(helixer_h2_subset, helixer_h2_subset_noutr)

baseline_extract_ids_hap2 <- c("FUNCG00000016430", "FUNCG00000016434", "FUNCG00000016444", "FUNCG00000013559", "FUNCG00000013560") # from the non dropped hap1 baseline
baseline_h2_subset <- extract_genes(bLusSve1_gff_h2, baseline_extract_ids_hap2)

#baseline_h2_subset |> as.data.frame() |> View()

inspect_hap2 <- suppressWarnings(GenomicRanges::sort(c(baseline_h2_subset, helixer_h2_subset_noutr)))

export(inspect_hap2,
       "temp/hap2_manual_curation_subset_edit1.gff3",
       format = "gff3")


# ==== FUNCG00000016430 steal the last cds from "_SUPER_35_000086" ======
# both are in the set.
# also adds a 1bp so perhaps this breaks the gene Yes.
inspect_hap2_edit2 <- drop_tx_cds_by_index(
  gr = inspect_hap2,
  tx_id = "_SUPER_35_000086.1",
  drop_idx = c(8),
  also_drop_exon = TRUE
)

inspect_hap2_edit3 <- make_manual_model_from_union(
  gr = inspect_hap2_edit2,
  gene_base = "FUNCG00000016430",
  drop_overlap_with = NULL,
  merge_with = c("_SUPER_35_000086"),
  drop_genes_after = c("_SUPER_35_000086"),
  inherit_mrna_cols = NULL,
  set_cds_phase = FALSE
)

# export(inspect_hap2_edit3,
#        "temp/hap2_manual_curation_subset_edit3.gff3",
#        format = "gff3")




# ===========


# FUNCG00000016434 steal the first cds from _SUPER_35_000060
# 
inspect_hap2_edit4 <- drop_tx_cds_by_index(
  gr = inspect_hap2_edit3,
  tx_id = "_SUPER_35_000060.1",
  drop_idx = c(2, 3, 4, 5, 6),
  also_drop_exon = TRUE
)


# export(inspect_hap2_edit4,
#        "temp/hap2_manual_curation_subset_edit4.gff3",
#        format = "gff3")

# add csd1, breaks the gene, needs 1bp insert to work.
inspect_hap2_edit5 <- make_manual_model_from_union(
  gr = inspect_hap2_edit4,
  gene_base = "FUNCG00000016434",
  drop_overlap_with = NULL,
  merge_with = c("_SUPER_35_000060"),
  drop_genes_after = c("_SUPER_35_000060"),
  inherit_mrna_cols = NULL,
  set_cds_phase = FALSE
)

# export(inspect_hap2_edit5,
#        "temp/hap2_manual_curation_subset_edit5.gff3",
#        format = "gff3")

# Add 14 upstream to CDS2, still not divisible by 3,
# however there is a splice dinucleotide and the sequence is proper.
inspect_hap2_edit5 <- set_gene_cds_terminal(inspect_hap2_edit5, "FUNCG00000016434", cds_order = 2, new_start = 2876491, set_cds_phase = FALSE)


# export(inspect_hap2_edit5_2,
#        "temp/hap2_manual_curation_subset_edit5_2.gff3",
#        format = "gff3")


# _SUPER_35_000065 instead of FUNCG00000016442 ??? (keeps the MHCI domain in a gene)
#Why we are not even looking at that, since it does not contain enough domains

# FUNCG00000016444 drop CDS8 its 1 bp. then its looks decent

inspect_hap2_edit6 <- drop_tx_cds_by_index(
  gr = inspect_hap2_edit5,
  tx_id = "FUNCM00000016444",
  drop_idx = c(8),
  also_drop_exon = TRUE
)

# export(inspect_hap2_edit6,
#        "temp/hap2_manual_curation_subset_edit6.gff3",
#        format = "gff3")


inspect_hap2_edit7 <- make_manual_model_from_union(
  gr = inspect_hap2_edit6,
  gene_base = "FUNCG00000013559",
  drop_overlap_with = NULL,
  merge_with = c("FUNCG00000013560"),
  drop_genes_after = c("FUNCG00000013560"),
  inherit_mrna_cols = NULL,
  set_cds_phase = FALSE
)

# export(inspect_hap2_edit7,
#        "temp/hap2_manual_curation_subset_edit7.gff3",
#        format = "gff3")

#inspect_hap2_edit7 |> as.data.frame() |> View()

inspect_hap2_edit8 <- make_tx_cds_span_by_index(
  gr = inspect_hap2_edit7,
  tx_id = "FUNCG00000013559.manual1", # The transcript mne
  from_idx = 2,
  to_idx = 3,
  replace = TRUE,
  also_make_exon = TRUE,
  source_value = "manual",
  phase_value = NA_integer_ # inherited from upstream
)

# export(inspect_hap2_edit8,
#        "temp/hap2_manual_curation_subset_edit8.gff3",
#        format = "gff3")


inspect_hap2_edit9 <- drop_short_cds_and_matching_exons(inspect_hap2_edit8, min_bp = 5)


hap2_renamed <- rename_remaining_super_genes(
  gr_super = inspect_hap2_edit9 ,
  gr_all = c(bLusSve1_gff_h2_clean, inspect_hap2_edit9 ),
  offset = 100L
)
inspect_hap2_edit10 <- hap2_renamed$gr

inspect_hap2_edit11 <- fix_parent_column(inspect_hap2_edit10)

final_hap2 <- suppressWarnings(GenomicRanges::sort(c(bLusSve1_gff_h2_clean, inspect_hap2_edit11)))

export(final_hap2,
       "final_data/bLusSve1.hap2.gff",
       format = "gff3")

