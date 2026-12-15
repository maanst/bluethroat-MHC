# align_and_nj_decipher.R
library(Biostrings)
library(DECIPHER)
library(ape)

align_and_nj_decipher <- function(in_fa,
                                  out_aln_fa,
                                  out_tree_nwk,
                                  out_aa_aln_fa = NULL,
                                  out_aa_tree_nwk = NULL) {
  stopifnot(file.exists(in_fa))
  dir.create(dirname(out_aln_fa), showWarnings = FALSE, recursive = TRUE)
  dir.create(dirname(out_tree_nwk), showWarnings = FALSE, recursive = TRUE)
  
  if (!is.null(out_aa_aln_fa)) {
    dir.create(dirname(out_aa_aln_fa), showWarnings = FALSE, recursive = TRUE)
  }
  if (!is.null(out_aa_tree_nwk)) {
    dir.create(dirname(out_aa_tree_nwk), showWarnings = FALSE, recursive = TRUE)
  }
  
  # read nucleotide CDS
  x <- Biostrings::readDNAStringSet(in_fa)
  
  # codon-aware nucleotide alignment
  aln_nt <- DECIPHER::AlignTranslation(x)
  
  # write nucleotide alignment
  Biostrings::writeXStringSet(aln_nt, out_aln_fa)
  
  # nucleotide NJ tree
  nt_mat <- ape::read.dna(out_aln_fa, format = "fasta")
  stopifnot(identical(rownames(nt_mat), names(aln_nt)))
  d_nt <- ape::dist.dna(nt_mat, model = "raw", pairwise.deletion = TRUE)
  tr_nt <- ape::nj(d_nt)
  ape::write.tree(tr_nt, file = out_tree_nwk)
  
  aa_result <- NULL
  
  # optional amino acid alignment + tree
  if (!is.null(out_aa_aln_fa) || !is.null(out_aa_tree_nwk)) {
    aa <- Biostrings::translate(x, if.fuzzy.codon = "X")
    aa_aln <- DECIPHER::AlignSeqs(aa)
    
    if (!is.null(out_aa_aln_fa)) {
      Biostrings::writeXStringSet(aa_aln, out_aa_aln_fa)
    }
    
    if (!is.null(out_aa_tree_nwk)) {
      aa_mat <- as.matrix(aa_aln)
      rownames(aa_mat) <- names(aa_aln)
      d_aa <- ape::dist.aa(aa_mat)
      tr_aa <- ape::nj(d_aa)
      ape::write.tree(tr_aa, file = out_aa_tree_nwk)
    }
    
    aa_result <- list(
      alignment = out_aa_aln_fa,
      tree = out_aa_tree_nwk
    )
  }
  
  invisible(list(
    nt_alignment = out_aln_fa,
    nt_tree = out_tree_nwk,
    aa = aa_result
  ))
}

# Example:
align_and_nj_decipher(
  in_fa           = "sequence_comparisons/cds_segments/MHCI_e3_nucleotide_extracts.fasta",
  out_aln_fa      = "sequence_comparisons/msa/MHCI_e3_nucleotide_extracts_aligned.fas",
  out_tree_nwk    = "sequence_comparisons/nwk/MHCI_e3_nucleotide_extracts_NJ_tree.nwk",
  out_aa_aln_fa   = "sequence_comparisons/msa/MHCI_e3_nucleotide_extracts_AA_aligned.fas",
  out_aa_tree_nwk = "sequence_comparisons/nwk/MHCI_e3_nucleotide_extracts_AA_NJ_tree.nwk"
)

align_and_nj_decipher(
  in_fa           = "sequence_comparisons/cds_segments/MHCIIB_e2_nucleotide_extracts.fasta",
  out_aln_fa      = "sequence_comparisons/msa/MHCIIB_e2_nucleotide_extracts_aligned.fas",
  out_tree_nwk    = "sequence_comparisons/nwk/MHCIIB_e2_nucleotide_extracts_NJ_tree.nwk",
  out_aa_aln_fa   = "sequence_comparisons/msa/MHCIIB_e2_nucleotide_extracts_AA_aligned.fas",
  out_aa_tree_nwk = "sequence_comparisons/nwk/MHCIIB_e2_nucleotide_extracts_AA_NJ_tree.nwk"
)