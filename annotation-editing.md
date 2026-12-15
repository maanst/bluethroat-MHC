---
editor_options: 
  markdown: 
    wrap: 72
---

# Manual GFF curation

Step 00 writes the curated annotations to `final_data/bLusSve1.hap1.gff` and `final_data/bLusSve1.hap2.gff`, replacing any existing files with those names.

The deposited hap1 annotation contains the MitoHiFi mitochondrial annotation, whereas step 00 retains the original EVM annotation for `MT`.

Files and objects

Baseline GFF (FUNC IDs):

- final_data/new_annotation_bLusSve1_hap1.gff
- final_data/new_annotation_bLusSve1_hap2.gff

Helixer GFF (SUPER IDs):

- final_data/new_annotation_hap1_helixer.gff3
- final_data/new_annotation_hap2_helixer.gff3

All edits happen in GRanges. Export intermediate
GFF3 files for JBrowse inspection.


<div style="border:1px solid #999; padding:10px; background:#faf0f0;">
<strong>NB!</strong><br>
Expected import warning Helixer files declare ##gff-version 3.2.1.
rtracklayer expects literal ##gff-version 3. Ignore the warning.
</div>

---

### Core functions in functions/edit_gff.R 

```
drop_genes(gr, gene_ids) 
```

Removes gene features by gene ID and all descendants (mRNA, CDS, exon, UTR).  
Strict: errors if any gene ID is missing.

```
extract_genes(gr, gene_ids) 
```

Extracts full gene models for the given gene IDs (gene + descendants).  
Strict: errors if any gene ID is missing.

```
strip_utrs_and_rebuild_helixer(gr)
```

For Helixer GRanges only. Drops UTR + old exons, rebuilds exons from CDS, updates gene/mRNA ranges to match CDS-only structure. Output should be valid for browsers.

```
validate_helixer_stripped(before, after)
```
Strict validation: no UTR, no NA types, exon matches CDS, correct Parent links. Errors if invalid.

```
make_manual_model_from_union(gr, gene_base, drop_overlap_with,
merge_with, drop_genes_after, manual_tag, source_value,
inherit_mrna_cols, set_cds_phase) 
```

Builds one “manual” transcript under a baseline gene by:

- taking CDS from gene_base
- optionally removing base CDS that overlap CDS from drop_overlap_with
(set NULL to skip)
- unioning remaining CDS with CDS from merge_with adding transcript gene_base.manual1 (or chosen tag) with CDS/exons =
union
- copying mRNA attributes from the original baseline mRNA to the manual
mRNA (GO terms etc)
- dropping other transcripts under gene_base so only the manual remains
- trimming the gene span to remaining children so the label moves in
JBrowse
- optionally setting CDS phases strictly (set_cds_phase = FALSE to allow
broken/experimental models)

```
update_coord_in_parent(gr, seqname, parent_id, old_coord, new_coord)
```

Edits one boundary in both CDS and exon for a given transcript (Parent).
It finds CDS/exon with start or end equal to old_coord on seqname and
updates to new_coord. Errors unless it finds exactly one CDS and one
exon.


Drop cds, especially useful for the 1bp cdses that helixer likes to add 
```
drop_tx_cds_by_index(
  gr = inspect_hap1_edit3,
  tx_id = "_SUPER_35_000103.1", # <- needs to be the transcript id
  drop_idx = c(2, 3,4,5), # <- what cds in a 5'->3' direction
  also_drop_exon = TRUE
  )
```

---

### Recommended workflow for a region


- Load baseline + helixer into GRanges with rtracklayer::import().
- Drop unwanted baseline genes from the “clean” baseline (for final
replacement later).
- Build a small inspection GFF: extract target baseline genes from the
original baseline (not dropped), extract target Helixer genes, strip
Helixer UTRs, combine, export.
- Inspect in JBrowse, decide what to merge/replace.
- Use make_manual_model_from_union() to create a manual transcript under
the baseline gene ID. Export and inspect.
- If needed, adjust coordinates in R with update_coord_in_parent(), export
and inspect.
- Once satisfied, rerun with set_cds_phase = TRUE for strict phase
validation.
- Use set_cds_phase = FALSE when testing coordinate shifts or potentially
broken models. Re-enable later for strict correctness.



<div style="border:1px solid #999; padding:10px; background:#e7f5e4;">
Practical notes  
Always export a new filename per edit step. JBrowse caching can confuse
you if you reuse filenames.
</div>




