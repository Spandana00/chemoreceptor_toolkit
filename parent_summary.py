import sys
import re
from collections import Counter

def main(gff_path):
    parent_counts = Counter()
    with open(gff_path) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9:
                continue
            attrs = fields[8]
            match = re.search(r'Parent=([^;]+)', attrs)
            if match:
                parent_counts[match.group(1)] += 1

    print(f"Found {len(parent_counts)} distinct Parent (family/gene) values:\n")
    for parent, count in sorted(parent_counts.items()):
        print(f"  Parent={parent}   ({count} exon lines)")

if __name__ == "__main__":
    main(sys.argv[1])
