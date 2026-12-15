# align_and_nj_msa.R
library(Biostrings)
library(msa)
library(ape)

align_and_nj_msa <- function(in_fa,
                             out_aln_fa,
                             out_tree_nwk,
                             msa_method = "Muscle") {
  stopifnot(file.exists(in_fa))
  dir.create(dirname(out_aln_fa), showWarnings = FALSE, recursive = TRUE)
  dir.create(dirname(out_tree_nwk), showWarnings = FALSE, recursive = TRUE)
  
  # read sequences
  x <- Biostrings::readDNAStringSet(in_fa)
  
  # align
  aln <- msa::msa(x, method = msa_method)
  
  # convert to DNAbin (keeps correct sequence names/order from msa)
  aln_dnabin <- msa::msaConvert(aln, type = "ape::DNAbin")
  
  # convert DNAbin -> DNAStringSet
  aln_set <- Biostrings::DNAStringSet(
    apply(as.character(aln_dnabin), 1, paste0, collapse = "")
  )
  names(aln_set) <- rownames(aln_dnabin)
  
  # write aligned fasta
  Biostrings::writeXStringSet(aln_set, out_aln_fa)
  
  # sanity check
  aln_mat <- ape::read.dna(out_aln_fa, format = "fasta")
  stopifnot(identical(rownames(aln_mat), names(aln_set)))
  
  # NJ tree
  d <- ape::dist.dna(aln_mat, model = "raw", pairwise.deletion = TRUE)
  tr <- ape::nj(d)
  ape::write.tree(tr, file = out_tree_nwk)
  
  invisible(list(alignment = out_aln_fa, tree = out_tree_nwk))
}

# Example:
align_and_nj_msa(
  in_fa        = "sequence_comparisons/bothHaps_MHCI_fullCDS_w_westerdahl.fa",
  out_aln_fa   = "sequence_comparisons/msa/bothHaps_MHCI_fullCDS_w_westerdahl_aligned.fas",
  out_tree_nwk = "sequence_comparisons/nwk/MHCI_initial_NJ_tree.nwk"
)

align_and_nj_msa(
  in_fa        = "sequence_comparisons/bothHaps_MHCIIB_fullCDS_w_westerdahl.fa",
  out_aln_fa   = "sequence_comparisons/msa/bothHaps_MHCIIB_fullCDS_w_westerdahl_aligned.fas",
  out_tree_nwk = "sequence_comparisons/nwk/MHCIIB_initial_NJ_tree.nwk"
)