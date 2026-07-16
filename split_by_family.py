import sys
import re
import os

# Family classification rules
GR_KEYWORDS = ["bitter", "sugar", "co2", "sweet"]
IR_KEYWORDS = ["orco", "novel", "ir"]

def classify_family(parent):
    p = parent.strip().lower()

    # OR: starts with a digit (1, 2A, 2B, 3, 5A, 7, etc.)
    if re.match(r'^\d', p):
        return "OR"

    # GR: taste-related keywords
    for kw in GR_KEYWORDS:
        if kw in p:
            return "GR"

    # IR: orco / novel / ir-named families
    for kw in IR_KEYWORDS:
        if kw in p:
            return "IR"

    return "UNKNOWN"


def main(gff_path):
    base = os.path.splitext(gff_path)[0]
    out_files = {
        "OR": open(f"{base}_OR.gff3", "w"),
        "GR": open(f"{base}_GR.gff3", "w"),
        "IR": open(f"{base}_IR.gff3", "w"),
        "UNKNOWN": open(f"{base}_UNKNOWN.gff3", "w"),
    }

    counts = {"OR": 0, "GR": 0, "IR": 0, "UNKNOWN": 0}
    unknown_parents = set()

    with open(gff_path) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                # write header/comment lines to all outputs
                for fh in out_files.values():
                    fh.write(line)
                continue

            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9:
                continue

            attrs = fields[8]
            match = re.search(r'Parent=([^;]+)', attrs)
            if not match:
                continue

            parent = match.group(1)
            family = classify_family(parent)
            counts[family] += 1
            if family == "UNKNOWN":
                unknown_parents.add(parent)

            out_files[family].write(line)

    for fh in out_files.values():
        fh.close()

    print("Split complete:")
    for family, count in counts.items():
        print(f"  {family}: {count} exon lines -> {base}_{family}.gff3")

    if unknown_parents:
        print(f"\nWARNING: {len(unknown_parents)} unclassified Parent value(s): {sorted(unknown_parents)}")
        print("Check these manually and let me know so we can fix the classification rule.")

if __name__ == "__main__":
    main(sys.argv[1])

