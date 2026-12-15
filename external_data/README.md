# External comparison data

These inputs were present unchanged in the original analysis project. Their sources and reuse terms are listed here; the repository’s MIT and CC BY 4.0 licenses do not replace the terms for third-party data.

## Westerdahl et al. (2022) full-length references

`MHCI_full_length_nucleotide_manuedit.fasta` and `MHCIIB_full_length_nucleotide_manuedit.fasta` are the manually curated full-length MHCI and MHCIIβ FASTAs in the Dryad deposit for Westerdahl et al. (2022), [10.5061/dryad.fqz612jv6](https://doi.org/10.5061/dryad.fqz612jv6). The Dryad file list includes both files and does not include an MHCIIA FASTA. The Dryad dataset is released under [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/).

Citation: Westerdahl H, Mellinger S, Sigeman H, et al. (2022). The genomic architecture of the passerine MHC region: High repeat content and contrasting evolutionary histories of single copy and tandemly duplicated MHC genes. *Molecular Ecology Resources*, 22, 2379–2395. [doi:10.1111/1755-0998.13614](https://doi.org/10.1111/1755-0998.13614).

## Rekdal et al. GenBank sequence references

- `Rekdal20182019_MHCIIbeta_e2_nucleotide.fixed.fasta` contains 1,294 accession-labelled MHCIIβ exon 2 records: 118 records MF769842–MF769959 from Rekdal et al. (2018), and 1,176 records MN332585–MN333760 from Rekdal et al. (2019).
- `Rekdal2018_MHCI_e3_nucleotide.fixed.fasta` contains 18 MHCI exon 3 records, MF769960–MF769977, from Rekdal et al. (2018).

The accessions in these FASTAs are GenBank records. NCBI states that it places no restrictions on use or distribution of GenBank data, while noting that submitters may assert intellectual-property rights in some data; see [NCBI’s GenBank data usage policy](https://www.ncbi.nlm.nih.gov/genbank/about/). Cite the source studies when using these records:

- Rekdal SL, Anmarkrud JA, Johnsen A, Lifjeld JT (2018). Genotyping strategy matters when analyzing hypervariable major histocompatibility complex—Experience from a passerine bird. *Ecology and Evolution*, 8, 1680–1692. [doi:10.1002/ece3.3757](https://doi.org/10.1002/ece3.3757). The article is open access under a Creative Commons Attribution license.
- Rekdal SL, Anmarkrud JA, Lifjeld JT, Johnsen A (2019). Extra-pair mating in a passerine bird with highly duplicated major histocompatibility complex class II: Preference for the golden mean. *Molecular Ecology*, 28, 5133–5144. [doi:10.1111/mec.15273](https://doi.org/10.1111/mec.15273). The article is open access under a Creative Commons Attribution license. Its associated Dryad data deposit, [10.5061/dryad.93tf68k](https://doi.org/10.5061/dryad.93tf68k), is released under CC0 1.0.

## Allele-to-study lookup

`allele_dataset.tsv` is a two-column lookup (`accession`, study label) used to color and group MHCIIβ alleles in the tree plots. It matches the file in the original project exactly. Its 118 `Rekdal2018` and 1,176 `Rekdal2019` accessions match the corresponding records in `Rekdal20182019_MHCIIbeta_e2_nucleotide.fixed.fasta`; the labels follow the accession ranges and source studies above. This project-prepared lookup is covered by the repository’s CC BY 4.0 data license.

## MHCIIA reference path in step 01

Step 01 also checks for `MHCIIA_full_length_nucleotide_manuedit.fasta` and would use it if supplied. That file is absent from both this repository and the original project’s `external_data/`; its provenance therefore cannot be established from the available files and documentation. The local MHCIIA comparison FASTA from the original project contains only the two bluethroat haplotype sequences, with no external reference sequence. The missing optional file is not included in this release, and its absence does not prevent step 01 from continuing.
