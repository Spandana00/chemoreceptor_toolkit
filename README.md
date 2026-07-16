# Chemoreceptor Annotation Toolkit

Helper scripts to speed up manual curation of chemosensory receptor (OR/GR/IR)
gene annotations produced by Kevin's Sapphyre pipeline, before final manual
annotation in Geneious Prime.

## Problem this solves

Sapphyre's output GFF3 mixes all chemoreceptor families (OR/GR/IR) together,
gives no indication of which annotations are well-supported vs. likely false
positives, and doesn't separate exon fragments into distinct candidate genes
when multiple receptors sit close together on the same scaffold. This toolkit
automates the first-pass triage so manual curation in Geneious starts from a
much cleaner picture.
👉 ** See [USAGE.md](USAGE.md) for a full step-by-step walkthrough.**
## Pipeline overview

1. **`split_by_family.py`** — splits Sapphyre's combined GFF3 into three
   separate files (OR / GR / IR) based on the `Parent=` attribute:
   - `Parent` starting with a digit (e.g. `1`, `2A`, `5A`) → OR
   - `Parent` containing bitter/sugar/co2/sweet → GR
   - `Parent` containing orco/novel → IR

2. **`blast_tag.py`** — extracts each exon's sequence from the genome FASTA
   (via `samtools faidx`), BLASTs it (`blastx`) against a local protein
   reference database built from a trusted reference species (currently a
   longhorn beetle OR/GR/IR reference set exported from Geneious), and writes
   the top hit back into the GFF3 as `blast_hit=`, `blast_pident=`,
   `blast_evalue=`. Exons with no real hit are tagged `blast_hit=NO_HIT`.

3. **`cluster_genes.py`** — groups exons on the same scaffold/strand into
   candidate gene calls based on a max-gap distance threshold (default
   50,000 bp), independent of Sapphyre's own `Parent` grouping (since that
   grouping can itself be wrong). Outputs:
   - `<prefix>_clustered.gff3` — original GFF3 + `candidate_gene=gene_N` tag
   - `<prefix>_gene_summary.tsv` — one row per candidate gene with exon
     count, BLAST hit count, and hit ratio, sorted worst-first, so the
     weakest / most likely garbage calls surface immediately.

4. **`splice_check.py`** *(in progress)* — will scan each exon-exon boundary
   for the canonical GT...AG splice donor/acceptor pattern and suggest
   corrected coordinates when the boundary doesn't match, without altering
   anything automatically.

## Requirements

- Python 3
- NCBI BLAST+ (`makeblastdb`, `blastx`) — `sudo apt install ncbi-blast+`
- `samtools` — `sudo apt install samtools`
- A genome FASTA (`.fna`), indexed with `samtools faidx genome.fna`
- A Sapphyre-output GFF3 (e.g. `*_resolve_coords.gff`)
- A trusted reference protein FASTA to BLAST against (exported from
  Geneious as one combined multi-FASTA file, or built from separate
  OR/GR/IR reference folders — see below)

## Building the BLAST reference database

Export reference protein sequences from Geneious (select documents →
File → Export → Document → FASTA format), combine into one file, then:

```bash
cat or_ref.fasta gr_ref.fasta ir_ref.fasta > beetle_reference.fasta
makeblastdb -in beetle_reference.fasta -dbtype prot -out beetle_db
blastdbcmd -db beetle_db -info   # sanity check
```

## Usage

```bash
# 1. Split combined GFF3 by family
python3 split_by_family.py <sapphyre_output.gff3>
# -> produces <prefix>_OR.gff3, _GR.gff3, _IR.gff3

# 2. Tag each family file with BLAST hits (repeat per family)
samtools faidx <genome.fna>   # one-time index
python3 blast_tag.py <family.gff3> <genome.fna> beetle_db <output_tagged.gff3>

# 3. Cluster exons into candidate genes (repeat per family)
python3 cluster_genes.py <tagged.gff3> <output_prefix> [max_gap_bp]
# max_gap_bp defaults to 50000 if omitted
```
### Finding a specific candidate gene

Candidate gene numbers (`candidate_gene=gene_N`) are assigned **globally
across the entire GFF3**, not restarted per scaffold. This means while
browsing one scaffold in Geneious you may see gene numbers jump (e.g. gene
14 then gene 16) — the missing number isn't an error, it simply belongs to
a different scaffold. To locate any specific gene number directly:

```bash
grep "candidate_gene=gene_N;" <clustered.gff3>
```

Replace `gene_N` with the number you're looking for (e.g. `gene_15`) — this
prints every exon belonging to that gene along with its scaffold and
coordinates.

Import the resulting `*_clustered.gff3` files into Geneious on top of the
NCBI genome assembly to see family, BLAST support, and candidate gene
grouping directly as feature notes, instead of chasing this information down
manually scaffold by scaffold.

## Status

- Family splitting — tested on *Anoplophora glabripennis* (Nacu 1.0)
  Sapphyre output: 201 OR / 115 GR / 15 IR exon lines, 0 unclassified.
- BLAST tagging — tested against a 700-sequence longhorn beetle
  OR/GR/IR reference set: 155/201 OR, 103/115 GR, 12/15 IR exons matched.
- Gene clustering — 33 OR / 15 GR / 2 IR candidate genes identified,
  ranked by BLAST support ratio to prioritize manual review.
- Splice site suggestion — not yet implemented.

## Notes / gotchas

- BLAST database is built from *combined* OR+GR+IR references (not three
  separate databases) so cross-family hits can reveal pipeline
  misclassification, not just confirm/deny within a single family.
- `blastx` is used (not `blastp`) so exon nucleotide sequences don't need
  manual translation or strand/frame handling — blastx checks all 6 frames.
- Gene clustering distance threshold (default 50kb) is a starting point,
  not validated against all scaffolds yet — tight tandem gene arrays may
  need a smaller threshold; very long real genes may need a larger one.

---

**P.S.** This README was written with the help of claude.ai — thanks Claude.
