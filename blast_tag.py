import sys
import subprocess
import re
import os

def extract_sequences(gff_path, genome_path, out_fasta):
    regions = []
    with open(gff_path) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9:
                continue
            scaffold, source, ftype, start, end, score, strand, frame, attrs = fields
            m = re.search(r'Name=([^;]+)', attrs)
            name = m.group(1) if m else f"{scaffold}_{start}_{end}"
            query_id = f"{scaffold}|{start}|{end}|{strand}|{name}"
            regions.append((query_id, scaffold, start, end))

    region_file = out_fasta + ".regions.txt"
    with open(region_file, "w") as rf:
        for _, scaffold, start, end in regions:
            rf.write(f"{scaffold}:{start}-{end}\n")

    cmd = ["samtools", "faidx", genome_path, "-r", region_file]
    result = subprocess.run(cmd, capture_output=True, text=True, check=True)

    seq_map = {}
    header, chunks = None, []
    for line in result.stdout.splitlines():
        if line.startswith(">"):
            if header is not None:
                seq_map[header] = "".join(chunks)
            header, chunks = line[1:].strip(), []
        else:
            chunks.append(line.strip())
    if header is not None:
        seq_map[header] = "".join(chunks)

    with open(out_fasta, "w") as of:
        for query_id, scaffold, start, end in regions:
            key = f"{scaffold}:{start}-{end}"
            seq = seq_map.get(key, "")
            if seq:
                of.write(f">{query_id}\n{seq}\n")

    os.remove(region_file)


def run_blastx(query_fasta, db, out_tsv, evalue="1e-5", threads=8):
    cmd = [
        "blastx", "-query", query_fasta, "-db", db,
        "-out", out_tsv, "-evalue", evalue, "-num_threads", str(threads),
        "-outfmt", "6 qseqid sseqid pident length evalue bitscore stitle",
        "-max_target_seqs", "1"
    ]
    subprocess.run(cmd, check=True)


def parse_top_hits(blast_tsv):
    top_hits = {}
    with open(blast_tsv) as f:
        for line in f:
            fields = line.rstrip("\n").split("\t")
            qseqid = fields[0]
            if qseqid not in top_hits:
                top_hits[qseqid] = {
                    "sseqid": fields[1],
                    "pident": fields[2],
                    "evalue": fields[4],
                    "stitle": fields[6] if len(fields) > 6 else fields[1]
                }
    return top_hits


def write_tagged_gff(gff_path, top_hits, out_gff):
    with open(gff_path) as f, open(out_gff, "w") as out:
        for line in f:
            if line.startswith("#") or not line.strip():
                out.write(line)
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9:
                out.write(line)
                continue
            scaffold, source, ftype, start, end, score, strand, frame, attrs = fields
            m = re.search(r'Name=([^;]+)', attrs)
            name = m.group(1) if m else f"{scaffold}_{start}_{end}"
            query_id = f"{scaffold}|{start}|{end}|{strand}|{name}"

            hit = top_hits.get(query_id)
            if hit:
                tag = f"blast_hit={hit['stitle']};blast_pident={hit['pident']};blast_evalue={hit['evalue']};"
            else:
                tag = "blast_hit=NO_HIT;"

            new_attrs = attrs.rstrip(";") + ";" + tag
            out.write("\t".join([scaffold, source, ftype, start, end, score, strand, frame, new_attrs]) + "\n")


def main():
    if len(sys.argv) < 5:
        print("Usage: python3 blast_tag.py <gff3> <genome.fna> <blast_db> <output.gff3>")
        sys.exit(1)

    gff_path, genome_path, db, out_gff = sys.argv[1:5]
    tmp_fasta = "tmp_exon_seqs.fasta"
    tmp_blast = "tmp_blast_results.tsv"

    print("Extracting exon sequences from genome...")
    extract_sequences(gff_path, genome_path, tmp_fasta)

    print("Running blastx against reference database...")
    run_blastx(tmp_fasta, db, tmp_blast)

    print("Parsing BLAST results...")
    top_hits = parse_top_hits(tmp_blast)
    print(f"  {len(top_hits)} queries got at least one hit")

    print("Writing tagged GFF3...")
    write_tagged_gff(gff_path, top_hits, out_gff)

    print("Cleaning up temporary files...")
    os.remove(tmp_fasta)
    os.remove(tmp_blast)

    print(f"Done. Output: {out_gff}")
if __name__ == "__main__":
    main()
