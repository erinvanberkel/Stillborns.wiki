Scripts to get the genotype file into plink format

```
python plink_convert.py \
>   --genotypes ultima/renamed_reports/ultima_genotypes_combined.snps \
>   --bed-map "SNPs_ Twist_Bovine_100K_SNP_TE-95409079.bed" \
>   --out bovine100k
```

```
#!/lustre/isaac24/scratch/evanberk/envs/python/bin/python3



"""Convert a long Illumina genotype report and a 4-column BED SNP map to PLINK PED/MAP.

The report must have SNP Name, Sample ID, Allele1 - Forward, and Allele2 - Forward
columns. Samples must occur in contiguous blocks, but SNP order within those blocks
may differ from the BED map. Missing markers are output as PLINK missing (0 0).
"""
import argparse
import csv
import sys
from collections import Counter
from pathlib import Path

parser = argparse.ArgumentParser()
parser.add_argument("--genotypes", required=True, help="Tab-delimited long Illumina genotype report")
parser.add_argument("--bed-map", required=True, help="4-column BED: chrom start end SNP_ID")
parser.add_argument("--out", required=True, help="Output prefix for .ped and .map")
parser.add_argument(
    "--duplicate-snps", choices=("error", "first"), default="first",
    help="How to handle repeated SNP IDs in the BED map (default: first keeps the first coordinate).",
)
args = parser.parse_args()

markers = []
seen_map = set()
skipped_duplicates = 0
with open(args.bed_map, newline="") as fh:
    for line_no, line in enumerate(fh, 1):
        fields = line.split()
        if not fields or fields[0].startswith("#"):
            continue
        if len(fields) < 4:
            sys.exit(f"Map line {line_no}: expected 4 columns")
        chrom, start, _end, snp = fields[:4]
        if snp in seen_map:
            if args.duplicate_snps == "error":
                sys.exit(f"Duplicate SNP ID in map: {snp}")
            skipped_duplicates += 1
            continue
        try:
            pos = int(start) + 1  # BED start is 0-based; PLINK position is 1-based.
        except ValueError:
            sys.exit(f"Map line {line_no}: BED start is not an integer: {start}")
        markers.append((chrom.removeprefix("chr"), snp, pos))
        seen_map.add(snp)

if not markers:
    sys.exit("No markers found in BED map")
if skipped_duplicates:
    print(f"Skipped {skipped_duplicates} repeated map entries; retained each SNP's first coordinate.", file=sys.stderr)

out = Path(args.out)
with open(out.with_suffix(".map"), "w") as map_out:
    for chrom, snp, pos in markers:
        map_out.write(f"{chrom}\t{snp}\t0\t{pos}\n")

required = {"SNP Name", "Sample ID", "Allele1 - Forward", "Allele2 - Forward"}
missing_alleles = {"", "-", ".", "NA", "N", "0"}
n_samples = 0
coverage = Counter()
closed_samples = set()


def write_sample(ped_out, sample, calls):
    global n_samples
    if sample is None:
        return
    n_samples += 1
    matched = sum(snp in calls for _, snp, _ in markers)
    coverage[matched] += 1
    ped_out.write(f"{sample}\t{sample}\t0\t0\t0\t-9")
    for _chrom, snp, _pos in markers:
        a1, a2 = calls.get(snp, ("0", "0"))
        ped_out.write(f"\t{a1}\t{a2}")
    ped_out.write("\n")
    print(f"{sample}: matched {matched}/{len(markers)} map markers", file=sys.stderr)

with open(args.genotypes, newline="") as source, open(out.with_suffix(".ped"), "w") as ped_out:
    reader = csv.DictReader(source, delimiter="\t")
    if reader.fieldnames is None:
        sys.exit("Genotype report has no header")
    absent = required - set(reader.fieldnames)
    if absent:
        sys.exit("Missing genotype columns: " + ", ".join(sorted(absent)))

    current_sample = None
    calls = {}
    for line_no, row in enumerate(reader, 2):
        sample = row["Sample ID"].strip()
        snp = row["SNP Name"].strip()
        if not sample or not snp:
            continue
        if sample != current_sample:
            if current_sample is not None:
                write_sample(ped_out, current_sample, calls)
                closed_samples.add(current_sample)
            if sample in closed_samples:
                sys.exit(f"{sample} reappears at input line {line_no}; sample records must be contiguous")
            current_sample = sample
            calls = {}
        if snp in calls:
            sys.exit(f"{sample}, input line {line_no}: duplicate SNP ID in this sample block: {snp}")
        a1 = row["Allele1 - Forward"].strip().upper()
        a2 = row["Allele2 - Forward"].strip().upper()
        calls[snp] = ("0", "0") if a1 in missing_alleles or a2 in missing_alleles else (a1, a2)

    if current_sample is None:
        sys.exit("No genotype rows found")
    write_sample(ped_out, current_sample, calls)

print(f"Wrote {out}.ped, {out}.map ({n_samples} samples, {len(markers)} markers)")
print("Sample marker-match counts: " + ", ".join(f"{count} x {n}" for n, count in sorted(coverage.items())))

```

