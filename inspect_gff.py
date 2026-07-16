import sys
from collections import Counter

def main(gff_path):
    counter = Counter()
    sample_lines = {}
    with open(gff_path) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9:
                continue
            attrs = fields[8]
            prefix = attrs[:40]
            counter[prefix] += 1
            if prefix not in sample_lines:
                sample_lines[prefix] = line.rstrip("\n")

    print(f"Found {sum(counter.values())} feature lines, {len(counter)} distinct attribute prefixes\n")
    for prefix, count in counter.most_common(20):
        print(f"[{count:>5}]  {sample_lines[prefix]}")

if __name__ == "__main__":
    main(sys.argv[1])
