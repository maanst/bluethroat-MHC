library(Biostrings)
library(pwalign)
library(dplyr)
library(readr)

# =================================================================
# 1. Load PFAM filtered gene list
# =================================================================

complete_genes <- readr::read_tsv(
  "sequence_comparisons/cds_segments/pfam_hits_by_gene.tsv",
  show_col_types = FALSE
)

mhc_i_keep <- complete_genes %>%
  filter(grepl("MHC_I", domains_passing)) %>%
  transmute(hap_gene = paste(hap, gene_id, sep = "|")) %>%
  pull(hap_gene) %>%
  unique()

mhciib_keep <- complete_genes %>%
  filter(grepl("MHC_II_beta", domains_passing)) %>%
  transmute(hap_gene = paste(hap, gene_id, sep = "|")) %>%
  pull(hap_gene) %>%
  unique()

# =================================================================
# 2. Alignment scoring
# =================================================================

nuc_submat <- pwalign::nucleotideSubstitutionMatrix(
  match = 2,
  mismatch = -3,
  baseOnly = FALSE
)

# =================================================================
# 3. Helper functions
# =================================================================

trim_start_set <- function(x, n = 0) {
  if (n == 0) return(x)
  
  keep <- width(x) > n
  x <- x[keep]
  
  if (length(x) == 0) {
    stop("All sequences were removed by trimming")
  }
  
  subseq(x, start = n + 1)
}

choose_reference <- function(ex) {
  w <- width(ex)
  ex[[which.min(abs(w - median(w)))]]
}

extract_one <- function(subject_seq,
                        ref,
                        submat,
                        gapOpening = 25,
                        gapExtension = 10,
                        min_coverage = 0.5) {
  
  a_fwd <- pwalign::pairwiseAlignment(
    pattern = ref,
    subject = subject_seq,
    type = "overlap",
    substitutionMatrix = submat,
    gapOpening = gapOpening,
    gapExtension = gapExtension
  )
  
  a_rev <- pwalign::pairwiseAlignment(
    pattern = ref,
    subject = reverseComplement(subject_seq),
    type = "overlap",
    substitutionMatrix = submat,
    gapOpening = gapOpening,
    gapExtension = gapExtension
  )
  
  if (score(a_fwd) >= score(a_rev)) {
    aln <- a_fwd
    was_rc <- FALSE
  } else {
    aln <- a_rev
    was_rc <- TRUE
  }
  
  pat <- strsplit(as.character(pattern(aln)), "", fixed = TRUE)[[1]]
  sub <- strsplit(as.character(subject(aln)), "", fixed = TRUE)[[1]]
  
  ref_cols <- pat != "-"
  frag_chars <- sub[ref_cols & sub != "-"]
  frag <- DNAString(paste0(frag_chars, collapse = ""))
  
  if (was_rc) {
    frag <- reverseComplement(frag)
  }
  
  if ((length(frag) / length(ref)) < min_coverage) {
    return(NULL)
  }
  
  frag
}

# =================================================================
# 4. MHCIIB exon 2 extraction
# =================================================================

full_raw <- readDNAStringSet(
  "sequence_comparisons/bothHaps_MHCIIB_fullCDS_w_westerdahl.fa"
)

outgroup_name <- "westerdahl|Tgut-DAB*1045_1"
outgroup_seq <- full_raw[names(full_raw) == outgroup_name]

full <- full_raw[!grepl("westerdahl", names(full_raw), ignore.case = TRUE)]

ex <- readDNAStringSet(
  "external_data/Rekdal20182019_MHCIIbeta_e2_nucleotide.fixed.fasta"
)

header_split <- strsplit(names(full), "\\|")
full_hap <- vapply(header_split, `[`, character(1), 1)
full_gene_id <- vapply(header_split, `[`, character(1), 3)
full_hap_gene <- paste(full_hap, full_gene_id, sep = "|")

keep <- full_hap_gene %in% mhciib_keep
full <- full[keep]
full_hap_gene <- full_hap_gene[keep]

if (length(outgroup_seq) == 1) {
  full <- c(full, outgroup_seq)
} else {
  warning("MHCIIB outgroup not found: ", outgroup_name)
}

message("MHCIIB PFAM filter kept ", length(full) - length(outgroup_seq), " sequences")
message("MHCIIB total with outgroup: ", length(full))

ex <- trim_start_set(ex, 0)
ref <- choose_reference(ex)

out_list <- lapply(
  full,
  extract_one,
  ref = ref,
  submat = nuc_submat,
  min_coverage = 0.5
)

keep <- !vapply(out_list, is.null, logical(1))
out <- DNAStringSet(out_list[keep])
names(out) <- names(full)[keep]

both <- c(ex, out)

writeXStringSet(
  both,
  filepath = "sequence_comparisons/cds_segments/MHCIIB_e2_nucleotide_extracts.fasta"
)

message("MHCIIB extracted ", length(out), " sequences")

# =================================================================
# 5. MHCI exon 3 extraction
# =================================================================

full_raw <- readDNAStringSet(
  "sequence_comparisons/bothHaps_MHCI_fullCDS_w_westerdahl.fa"
)

outgroup_name <- "westerdahl|Tgut-UA*1045_1"
outgroup_seq <- full_raw[names(full_raw) == outgroup_name]

full <- full_raw[!grepl("westerdahl", names(full_raw), ignore.case = TRUE)]

ex <- readDNAStringSet(
  "external_data/Rekdal2018_MHCI_e3_nucleotide.fixed.fasta"
)

header_split <- strsplit(names(full), "\\|")
full_hap <- vapply(header_split, `[`, character(1), 1)
full_gene_id <- vapply(header_split, `[`, character(1), 3)
full_hap_gene <- paste(full_hap, full_gene_id, sep = "|")

keep <- full_hap_gene %in% mhc_i_keep
full <- full[keep]
full_hap_gene <- full_hap_gene[keep]

if (length(outgroup_seq) == 1) {
  full <- c(full, outgroup_seq)
} else {
  warning("MHCI outgroup not found: ", outgroup_name)
}

message("MHCI PFAM filter kept ", length(full) - length(outgroup_seq), " sequences")
message("MHCI total with outgroup: ", length(full))

ex <- trim_start_set(ex, 1)
ref <- choose_reference(ex)

out_list <- lapply(
  full,
  extract_one,
  ref = ref,
  submat = nuc_submat,
  min_coverage = 0.5
)

keep <- !vapply(out_list, is.null, logical(1))
out <- DNAStringSet(out_list[keep])
names(out) <- names(full)[keep]

both <- c(ex, out)

writeXStringSet(
  both,
  filepath = "sequence_comparisons/cds_segments/MHCI_e3_nucleotide_extracts.fasta"
)

message("MHCI extracted ", length(out), " sequences")