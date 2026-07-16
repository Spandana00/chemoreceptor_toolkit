import sys
import re

def parse_gff(gff_path):
    features = []
    header_lines = []
    with open(gff_path) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                header_lines.append(line)
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9:
                continue
            scaffold, source, ftype, start, end, score, strand, frame, attrs = fields
            hit_match = re.search(r'blast_hit=([^;]+)', attrs)
            has_hit = hit_match and hit_match.group(1) != "NO_HIT"
            features.append({
                "scaffold": scaffold, "source": source, "ftype": ftype,
                "start": int(start), "end": int(end), "score": score,
                "strand": strand, "frame": frame, "attrs": attrs,
                "has_hit": has_hit
            })
    return header_lines, features


def cluster_features(features, max_gap):
    # group by scaffold + strand first
    groups = {}
    for feat in features:
        key = (feat["scaffold"], feat["strand"])
        groups.setdefault(key, []).append(feat)

    clusters = []
    for (scaffold, strand), feats in groups.items():
        feats.sort(key=lambda x: x["start"])
        current_cluster = [feats[0]]
        for feat in feats[1:]:
            gap = feat["start"] - current_cluster[-1]["end"]
            if gap <= max_gap:
                current_cluster.append(feat)
            else:
                clusters.append((scaffold, strand, current_cluster))
                current_cluster = [feat]
        clusters.append((scaffold, strand, current_cluster))
    return clusters


def main():
    if len(sys.argv) < 3:
        print("Usage: python3 cluster_genes.py <tagged_gff3> <output_prefix> [max_gap_bp]")
        sys.exit(1)

    gff_path = sys.argv[1]
    out_prefix = sys.argv[2]
    max_gap = int(sys.argv[3]) if len(sys.argv) > 3 else 50000

    header_lines, features = parse_gff(gff_path)
    clusters = cluster_features(features, max_gap)

    # sort clusters by hit ratio ascending (worst first)
    cluster_stats = []
    for scaffold, strand, feats in clusters:
        n = len(feats)
        n_hits = sum(1 for f in feats if f["has_hit"])
        ratio = n_hits / n if n else 0
        start = min(f["start"] for f in feats)
        end = max(f["end"] for f in feats)
        cluster_stats.append({
            "scaffold": scaffold, "strand": strand, "feats": feats,
            "n_exons": n, "n_hits": n_hits, "ratio": ratio,
            "start": start, "end": end
        })

    cluster_stats.sort(key=lambda c: c["ratio"])

    # write summary TSV
    summary_path = f"{out_prefix}_gene_summary.tsv"
    with open(summary_path, "w") as sf:
        sf.write("candidate_gene\tscaffold\tstrand\tstart\tend\tn_exons\tn_hits\thit_ratio\n")
        for i, c in enumerate(cluster_stats, 1):
            sf.write(f"gene_{i}\t{c['scaffold']}\t{c['strand']}\t{c['start']}\t{c['end']}\t{c['n_exons']}\t{c['n_hits']}\t{c['ratio']:.2f}\n")

    # write tagged GFF3 with candidate_gene attribute
    # need scaffold order preserved; assign candidate_gene ids by position order per scaffold for readability
    by_scaffold_order = sorted(cluster_stats, key=lambda c: (c["scaffold"], c["start"]))
    gene_id_map = {id(c): i for i, c in enumerate(by_scaffold_order, 1)}

    out_gff = f"{out_prefix}_clustered.gff3"
    with open(out_gff, "w") as out:
        for line in header_lines:
            out.write(line)
        for c in by_scaffold_order:
            gene_num = gene_id_map[id(c)]
            for feat in c["feats"]:
                new_attrs = feat["attrs"].rstrip(";") + f";candidate_gene=gene_{gene_num};"
                out.write("\t".join([
                    feat["scaffold"], feat["source"], feat["ftype"],
                    str(feat["start"]), str(feat["end"]), feat["score"],
                    feat["strand"], feat["frame"], new_attrs
                ]) + "\n")

    print(f"Found {len(cluster_stats)} candidate genes (max_gap={max_gap}bp)")
    print(f"Summary (worst hit-ratio first): {summary_path}")
    print(f"Clustered GFF3: {out_gff}")
    print("\nWorst 10 candidate genes by hit ratio:")
    for c in cluster_stats[:10]:
        print(f"  {c['scaffold']} {c['strand']} {c['start']}-{c['end']}  exons={c['n_exons']} hits={c['n_hits']} ratio={c['ratio']:.2f}")

if __name__ == "__main__":
    main()
