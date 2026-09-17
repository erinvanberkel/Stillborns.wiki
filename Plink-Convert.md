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
```
plink --file bovine100k --cow --allow-extra-chr \
>   --make-bed --out bovine100k_raw
PLINK v1.9.0-b.8 64-bit (22 Oct 2024)              cog-genomics.org/plink/1.9/
(C) 2005-2024 Shaun Purcell, Christopher Chang   GNU General Public License v3
Logging to bovine100k_raw.log.
Options in effect:
  --allow-extra-chr
  --cow
  --file bovine100k
  --make-bed
  --out bovine100k_raw

191513 MB RAM detected; reserving 95756 MB for main workspace.
.ped scan complete (for binary autoconversion).
Performing single-pass .bed write (101359 variants, 96 cattle).
--file: bovine100k_raw-temporary.bed + bovine100k_raw-temporary.bim +
bovine100k_raw-temporary.fam written.
101359 variants loaded from .bim file.
96 cattle (0 males, 0 females, 96 ambiguous) loaded from .fam.
Ambiguous sex IDs written to bovine100k_raw.nosex .
Using 1 thread (no multithreaded calculations invoked).
Before main variant filters, 96 founders and 0 nonfounders present.
Calculating allele frequencies... done.
Warning: Nonmissing nonmale Y chromosome genotype(s) present; many commands
treat these as missing.
Total genotyping rate is 0.748664.
101359 variants and 96 cattle pass filters and QC.
Note: No phenotypes present.
--make-bed to bovine100k_raw.bed + bovine100k_raw.bim + bovine100k_raw.fam ...
done.
```

```
plink --bfile bovine100k_raw \
>   --cow --allow-extra-chr \
>   --autosome \
>   --snps-only just-acgt \
>   --geno 0.05 \
>   --make-bed \
>   --out bovine100k_geno
PLINK v1.9.0-b.8 64-bit (22 Oct 2024)              cog-genomics.org/plink/1.9/
(C) 2005-2024 Shaun Purcell, Christopher Chang   GNU General Public License v3
Logging to bovine100k_geno.log.
Options in effect:
  --allow-extra-chr
  --autosome
  --bfile bovine100k_raw
  --cow
  --geno 0.05
  --make-bed
  --out bovine100k_geno
  --snps-only just-acgt

191513 MB RAM detected; reserving 95756 MB for main workspace.
96992 out of 101359 variants loaded from .bim file.
96 cattle (0 males, 0 females, 96 ambiguous) loaded from .fam.
Ambiguous sex IDs written to bovine100k_geno.nosex .
Using 1 thread (no multithreaded calculations invoked).
Before main variant filters, 96 founders and 0 nonfounders present.
Calculating allele frequencies... done.
Total genotyping rate is 0.781122.
20998 variants removed due to missing genotype data (--geno).
75994 variants and 96 cattle pass filters and QC.
Note: No phenotypes present.
--make-bed to bovine100k_geno.bed + bovine100k_geno.bim + bovine100k_geno.fam
... done.
```

```
 # Step 2: now filter samples and rare SNPs.
(plink) [evanberk@login2 100k_genotypes]$ plink --bfile bovine100k_geno \
>   --cow \
>   --mind 0.10 \
>   --maf 0.01 \
>   --make-bed \
>   --out bovine100k_qc
PLINK v1.9.0-b.8 64-bit (22 Oct 2024)              cog-genomics.org/plink/1.9/
(C) 2005-2024 Shaun Purcell, Christopher Chang   GNU General Public License v3
Logging to bovine100k_qc.log.
Options in effect:
  --bfile bovine100k_geno
  --cow
  --maf 0.01
  --make-bed
  --mind 0.10
  --out bovine100k_qc

191513 MB RAM detected; reserving 95756 MB for main workspace.
75994 variants loaded from .bim file.
96 cattle (0 males, 0 females, 96 ambiguous) loaded from .fam.
Ambiguous sex IDs written to bovine100k_qc.nosex .
1 cow removed due to missing genotype data (--mind).
ID written to bovine100k_qc.irem .
Using 1 thread (no multithreaded calculations invoked).
Before main variant filters, 95 founders and 0 nonfounders present.
Calculating allele frequencies... done.
Total genotyping rate in remaining samples is 0.998608.
6753 variants removed due to minor allele threshold(s)
(--maf/--max-maf/--mac/--max-mac).
69241 variants and 95 cattle pass filters and QC.
Note: No phenotypes present.
--make-bed to bovine100k_qc.bed + bovine100k_qc.bim + bovine100k_qc.fam ...
done.

```
wc -l bovine100k_geno.bim bovine100k_qc.bim bovine100k_qc.fam
  75994 bovine100k_geno.bim
  69241 bovine100k_qc.bim
     95 bovine100k_qc.fam
 145330 total
```

```
plink --bfile bovine100k_qc --cow \
>   --missing --freq \
>   --out bovine100k_qc_stats
PLINK v1.9.0-b.8 64-bit (22 Oct 2024)              cog-genomics.org/plink/1.9/
(C) 2005-2024 Shaun Purcell, Christopher Chang   GNU General Public License v3
Logging to bovine100k_qc_stats.log.
Options in effect:
  --bfile bovine100k_qc
  --cow
  --freq
  --missing
  --out bovine100k_qc_stats

191513 MB RAM detected; reserving 95756 MB for main workspace.
69241 variants loaded from .bim file.
95 cattle (0 males, 0 females, 95 ambiguous) loaded from .fam.
Ambiguous sex IDs written to bovine100k_qc_stats.nosex .
Using 1 thread (no multithreaded calculations invoked).
Before main variant filters, 95 founders and 0 nonfounders present.
Calculating allele frequencies... done.
Total genotyping rate is 0.998609.
--freq: Allele frequencies (founders only) written to bovine100k_qc_stats.frq .
--missing: Sample missing data report written to bovine100k_qc_stats.imiss, and
variant-based missing data report written to bovine100k_qc_stats.lmiss.
(plink) [evanberk@login2 100k_genotypes]$ cat bovine100k_qc.irem
110M    110M

```
plink --bfile bovine100k_geno --cow \
>   --missing \
>   --out bovine100k_geno_missing
PLINK v1.9.0-b.8 64-bit (22 Oct 2024)              cog-genomics.org/plink/1.9/
(C) 2005-2024 Shaun Purcell, Christopher Chang   GNU General Public License v3
Logging to bovine100k_geno_missing.log.
Options in effect:
  --bfile bovine100k_geno
  --cow
  --missing
  --out bovine100k_geno_missing

191513 MB RAM detected; reserving 95756 MB for main workspace.
75994 variants loaded from .bim file.
96 cattle (0 males, 0 females, 96 ambiguous) loaded from .fam.
Ambiguous sex IDs written to bovine100k_geno_missing.nosex .
Using 1 thread (no multithreaded calculations invoked).
Before main variant filters, 96 founders and 0 nonfounders present.
Calculating allele frequencies... done.
Total genotyping rate is 0.988211.
--missing: Sample missing data report written to bovine100k_geno_missing.imiss,
and variant-based missing data report written to bovine100k_geno_missing.lmiss.
```

```
sort -k6,6gr bovine100k_geno_missing.imiss | head
110M 110M          Y    75952    75994   0.9994
 70M  70M          Y     4790    75994  0.06303
 86M  86M          Y     3948    75994  0.05195
 61M  61M          Y      402    75994  0.00529
 87M  87M          Y      217    75994 0.002855
180M 180M          Y      164    75994 0.002158
 52M  52M          Y       99    75994 0.001303
171M 171M          Y       88    75994 0.001158
  9M   9M          Y       87    75994 0.001145
152M 152M          Y       46    75994 0.0006053
```
```
plink --bfile bovine100k_qc --cow \
>   --indep-pairwise 50 5 0.5 \
>   --out bovine100k_ldpruned
PLINK v1.9.0-b.8 64-bit (22 Oct 2024)              cog-genomics.org/plink/1.9/
(C) 2005-2024 Shaun Purcell, Christopher Chang   GNU General Public License v3
Logging to bovine100k_ldpruned.log.
Options in effect:
  --bfile bovine100k_qc
  --cow
  --indep-pairwise 50 5 0.5
  --out bovine100k_ldpruned

191513 MB RAM detected; reserving 95756 MB for main workspace.
69241 variants loaded from .bim file.
95 cattle (0 males, 0 females, 95 ambiguous) loaded from .fam.
Ambiguous sex IDs written to bovine100k_ldpruned.nosex .
Using 1 thread (no multithreaded calculations invoked).
Before main variant filters, 95 founders and 0 nonfounders present.
Calculating allele frequencies... done.
Total genotyping rate is 0.998609.
69241 variants and 95 cattle pass filters and QC.
Note: No phenotypes present.
Pruned 2932 variants from chromosome 1, leaving 1327.
Pruned 2582 variants from chromosome 2, leaving 1181.
Pruned 2418 variants from chromosome 3, leaving 1145.
Pruned 2315 variants from chromosome 4, leaving 864.
Pruned 2476 variants from chromosome 5, leaving 804.
Pruned 2251 variants from chromosome 6, leaving 1048.
Pruned 1889 variants from chromosome 7, leaving 1006.
Pruned 2006 variants from chromosome 8, leaving 981.
Pruned 1946 variants from chromosome 9, leaving 931.
Pruned 1917 variants from chromosome 10, leaving 1011.
Pruned 2128 variants from chromosome 11, leaving 932.
Pruned 1561 variants from chromosome 12, leaving 628.
Pruned 1488 variants from chromosome 13, leaving 873.
Pruned 1625 variants from chromosome 14, leaving 679.
Pruned 1610 variants from chromosome 15, leaving 684.
Pruned 1335 variants from chromosome 16, leaving 729.
Pruned 1455 variants from chromosome 17, leaving 732.
Pruned 1322 variants from chromosome 18, leaving 587.
Pruned 1413 variants from chromosome 19, leaving 528.
Pruned 1489 variants from chromosome 20, leaving 569.
Pruned 1351 variants from chromosome 21, leaving 520.
Pruned 1171 variants from chromosome 22, leaving 534.
Pruned 1123 variants from chromosome 23, leaving 532.
Pruned 1174 variants from chromosome 24, leaving 577.
Pruned 847 variants from chromosome 25, leaving 512.
Pruned 811 variants from chromosome 26, leaving 529.
Pruned 956 variants from chromosome 27, leaving 458.
Pruned 862 variants from chromosome 28, leaving 485.
Pruned 877 variants from chromosome 29, leaving 525.
Pruning complete.  47330 of 69241 variants removed.
Marker lists written to bovine100k_ldpruned.prune.in and
bovine100k_ldpruned.prune.out .
```

```
plink --bfile bovine100k_qc --cow \
>   --extract bovine100k_ldpruned.prune.in \
>   --het \
>   --out bovine100k_inbreeding
PLINK v1.9.0-b.8 64-bit (22 Oct 2024)              cog-genomics.org/plink/1.9/
(C) 2005-2024 Shaun Purcell, Christopher Chang   GNU General Public License v3
Logging to bovine100k_inbreeding.log.
Options in effect:
  --bfile bovine100k_qc
  --cow
  --extract bovine100k_ldpruned.prune.in
  --het
  --out bovine100k_inbreeding

191513 MB RAM detected; reserving 95756 MB for main workspace.
69241 variants loaded from .bim file.
95 cattle (0 males, 0 females, 95 ambiguous) loaded from .fam.
Ambiguous sex IDs written to bovine100k_inbreeding.nosex .
--extract: 21911 variants remaining.
Using 1 thread (no multithreaded calculations invoked).
Before main variant filters, 95 founders and 0 nonfounders present.
Calculating allele frequencies... done.
Total genotyping rate is 0.99851.
21911 variants and 95 cattle pass filters and QC.
Note: No phenotypes present.
--het: 21911 variants scanned, report written to bovine100k_inbreeding.het .
```

```
 plink --bfile bovine100k_qc --cow \
>   --homozyg \
>   --homozyg-snp 50 \
>   --homozyg-kb 1000 \
>   --homozyg-density 50 \
>   --homozyg-gap 1000 \
>   --homozyg-window-snp 50 \
>   --homozyg-window-het 1 \
>   --homozyg-window-missing 5 \
>   --homozyg-window-threshold 0.05 \
>   --out bovine100k_roh
PLINK v1.9.0-b.8 64-bit (22 Oct 2024)              cog-genomics.org/plink/1.9/
(C) 2005-2024 Shaun Purcell, Christopher Chang   GNU General Public License v3
Logging to bovine100k_roh.log.
Options in effect:
  --bfile bovine100k_qc
  --cow
  --homozyg
  --homozyg-density 50
  --homozyg-gap 1000
  --homozyg-kb 1000
  --homozyg-snp 50
  --homozyg-window-het 1
  --homozyg-window-missing 5
  --homozyg-window-snp 50
  --homozyg-window-threshold 0.05
  --out bovine100k_roh

191513 MB RAM detected; reserving 95756 MB for main workspace.
69241 variants loaded from .bim file.
95 cattle (0 males, 0 females, 95 ambiguous) loaded from .fam.
Ambiguous sex IDs written to bovine100k_roh.nosex .
Using 1 thread (no multithreaded calculations invoked).
Before main variant filters, 95 founders and 0 nonfounders present.
Calculating allele frequencies... done.
Total genotyping rate is 0.998609.
69241 variants and 95 cattle pass filters and QC.
Note: No phenotypes present.
--homozyg: Scan complete, found 4905 ROH.
Results saved to bovine100k_roh.hom + bovine100k_roh.hom.indiv +
bovine100k_roh.hom.summary .
```

```
AUTOSOME_KB=2700000
(plink) [evanberk@login2 100k_genotypes]$ awk -v genome_kb="$AUTOSOME_KB" 'BEGIN {OFS="\t"}
  NR==1 {
    for (i=1; i<=NF; i++) {
      if ($i == "FID") fid=i
      if ($i == "IID") iid=i
      if ($i == "NSEG") nseg=i
      if ($i == "KB") kb=i
    }
    print "FID", "IID", "NSEG", "KB_ROH", "F_ROH"
    next
  }
  {print $fid, $iid, $nseg, $kb, $kb/genome_kb}'   bovine100k_roh.hom.indiv > bovine100k_froh.tsv
(plink) [evanberk@login2 100k_genotypes]$ column -t bovine100k_froh.tsv
FID   IID   NSEG  KB_ROH  F_ROH
44M   44M   58    520487  0.192773
52M   52M   51    458603  0.169853
61M   61M   54    438455  0.162391
70M   70M   59    284838  0.105496
78M   78M   52    747380  0.276807
87M   87M   46    363644  0.134683
96M   96M   51    473175  0.17525
153M  153M  38    357150  0.132278
162M  162M  55    324023  0.120009
171M  171M  51    406213  0.150449
180M  180M  57    858873  0.318101
18M   18M   52    305404  0.113113
45M   45M   58    409661  0.151726
53M   53M   53    439445  0.162757
63M   63M   53    436313  0.161597
71M   71M   56    415671  0.153952
79M   79M   48    262343  0.0971641
88M   88M   66    430527  0.159454
9M    9M    45    356207  0.131929
97M   97M   59    447359  0.165689
154M  154M  55    467922  0.173304
163M  163M  58    565076  0.209287
172M  172M  53    423929  0.157011
181M  181M  64    477294  0.176776
27M   27M   89    459715  0.170265
46M   46M   44    309862  0.114764
54M   54M   49    290946  0.107758
64M   64M   33    219632  0.0813452
72M   72M   46    396339  0.146792
80M   80M   51    582539  0.215755
89M   89M   50    379174  0.140435
99M   99M   45    307934  0.11405
```




