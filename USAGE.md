# Step-by-Step Usage Guide

This walks through the full process, start to finish, for one genome. Repeat
the whole thing per genome you're annotating.

## 0. One-time setup (per machine)

Install required tools:
```bash
sudo apt install ncbi-blast+ samtools
```

Clone this repo (if not already on the machine):
```bash
git clone https://github.com/Spandana00/chemoreceptor_toolkit.git
cd chemoreceptor_toolkit
```

## 1. Build the BLAST reference database (one-time, reused across genomes)

In **Geneious**:
1. Open the folder containing your trusted reference sequences (e.g. OR/GR/IR
   database folders).
2. Click into one family folder (e.g. "OR Database"), click a sequence, then
   `Ctrl+A` to select all sequences inside it.
3. **File → Export → Document** → choose **FASTA** as the format → save
   anywhere convenient (Geneious will name the file automatically, e.g.
   `181 documents from OR Database.fasta`).
4. Repeat for each other family folder (GR, IR, etc).
5. Move/rename the exported files into your `chemoreceptor_toolkit` folder,
   e.g. `or_ref.fasta`, `gr_ref.fasta`, `ir_ref.fasta`.

In the terminal:
```bash
cd ~/chemoreceptor-toolkit
cat or_ref.fasta gr_ref.fasta ir_ref.fasta > beetle_reference.fasta
grep -c "^>" beetle_reference.fasta      # sanity check: total sequence count

makeblastdb -in beetle_reference.fasta -dbtype prot -out beetle_db
blastdbcmd -db beetle_db -info           # confirms DB built correctly
```

You only need to do this once, unless your reference set changes. The `beetle_db.*` files it creates are what every future BLAST search will run against.

## 2. Get your Sapphyre GFF3 and genome FASTA ready

You need two files from your Sapphyre pipeline run:
- The final resolved GFF3, e.g. `.../iteration2/outlier/resolve/ORGRv3_resolve_coords.gff`
- The NCBI genome FASTA used as input to that Sapphyre run, e.g. `GCA_XXXXXXXXX.X_name_genomic.fna`

If you're not sure where these are, search for them:
```bash
find ~/sapphyre-workspace -iname "*resolve_coords*"
find ~/sapphyre-workspace -iname "*.fna"
```

Index the genome (one-time per genome):
```bash
samtools faidx /path/to/GCA_XXXXXXXXX.X_name_genomic.fna
```

## 3. Split the GFF3 by family (OR / GR / IR)

```bash
python3 split_by_family.py /path/to/ORGRv3_resolve_coords.gff
```

Check the printed counts — should sum to your total exon count with zero
`UNKNOWN` lines. If you see unclassified `Parent=` values, tell me the exact
values and we'll extend the classification rule in `split_by_family.py`.

This produces three files next to the original:
ORGRv3_resolve_coords_OR.gff3
ORGRv3_resolve_coords_GR.gff3
ORGRv3_resolve_coords_IR.gff3

## 4. BLAST-tag each family file

Run once per family (OR, GR, IR):
```bash
python3 blast_tag.py \
  /path/to/ORGRv3_resolve_coords_OR.gff3 \
  /path/to/GCA_XXXXXXXXX.X_name_genomic.fna \
  beetle_db \
  /path/to/ORGRv3_resolve_coords_OR_tagged.gff3
```
(swap `_OR` for `_GR` / `_IR` for the other two families)

This adds `blast_hit=`, `blast_pident=`, `blast_evalue=` to every exon.
`blast_hit=NO_HIT` means no real match was found against the reference set.

## 5. Cluster exons into candidate genes

Run once per tagged family file:
```bash
python3 cluster_genes.py \
  /path/to/ORGRv3_resolve_coords_OR_tagged.gff3 \
  /path/to/OR
```
(swap the input file and output prefix for GR and IR)

Optional third argument sets the max gap (bp) allowed between exons in the
same gene — defaults to 50000 if omitted:
```bash
python3 cluster_genes.py <tagged.gff3> <prefix> 20000
```

This produces:
- `<prefix>_clustered.gff3` — ready to import into Geneious
- `<prefix>_gene_summary.tsv` — one row per candidate gene, sorted
  worst-hit-ratio-first, with a `likely_false_positive` column
  (`TRUE` = zero BLAST hits across all exons in that gene)

## 6. Review in Geneious

1. Import the NCBI genome FASTA into Geneious (if not already done).
2. Import `<prefix>_clustered.gff3` on top of it, once per family.
3. Open `<prefix>_gene_summary.tsv` (any text editor or spreadsheet app) to
   see candidate genes ranked worst-first — start manual review from the top
   of that list, since those are your highest-priority likely false
   positives.
4. In Geneious, use the `candidate_gene=gene_N` label to find a specific
   gene's exons. Gene numbers are **global across the whole GFF3**, not
   restarted per scaffold — if a number seems to be missing while browsing
   one scaffold, it's just on a different one. Confirm any specific gene
   number directly with:
```bash
   grep "candidate_gene=gene_N;" <clustered.gff3>
```

## 7. Splice site suggestions

Not yet implemented — coming next.

---

## Troubleshooting

- **`FileNotFoundError` on the GFF3 or genome path** — the file has likely
  moved or been renamed since a previous run. Use `find ~ -iname "*keyword*"`
  to relocate it rather than guessing the path.
- **Geneious export saves under an auto-generated name** instead of the
  filename you typed (e.g. `181 documents from OR Database.fasta`) — this is
  normal Geneious behavior for multi-document exports; just `mv` it to the
  name you want afterward.
- **`blastx` warning: "Examining 5 or more matches is recommended"** — this
  is a benign BLAST warning, not an error; can be ignored.
