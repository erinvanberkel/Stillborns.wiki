Make a gene list

```
python - <<'PY'
> import gzip
> import re
>
> gtf = "/lustre/isaac24/scratch/evanberk/vep/ensembl-vep/Bos_taurus_wagyu.ASM4028618v1.115.ncbi_seqids.sorted.gtf.gz"
> out = "/lustre/isaac24/scratch/evanberk/stillborn_wagyuref/wagyu_geneid_to_name.tsv"
>
> gene_id_re = re.compile(r'gene_id "([^"]+)"')
> gene_name_re = re.compile(r'gene_name "([^"]+)"')
>
> seen = {}
>
> with gzip.open(gtf, "rt") as f:
>     for line in f:
>         if line.startswith("#"):
>             continue
>         fields = line.rstrip("\n").split("\t")
>         if len(fields) != 9:
>             continue
>
>         attrs = fields[8]
>         gid = gene_id_re.search(attrs)
>         gname = gene_name_re.search(attrs)
>
>         if gid and gname:
>             seen[gid.group(1)] = gname.group(1)
>
> with open(out, "w") as o:
>     o.write("Gene\tGene_name\n")
>     for gid in sorted(seen):
>         o.write(f"{gid}\t{seen[gid]}\n")
>
> print(f"Wrote {out}")
> print(f"Mapped {len(seen)} genes")
> PY
Wrote /lustre/isaac24/scratch/evanberk/stillborn_wagyuref/wagyu_geneid_to_name.tsv
Mapped 27132 genes
```

Attach gene list to vep tsv
```
python - <<'PY'
vep_tsv = "/lustre/isaac24/scratch/evanberk/stillborn_wagyuref/stillborn_homalt_cases_not_noncases_gff.tsv"
map_tsv = "/lustre/isaac24/scratch/evanberk/stillborn_wagyuref/wagyu_geneid_to_name.tsv"
out_tsv = "/lustre/isaac24/scratch/evanberk/stillborn_wagyuref/stillborn_homalt_cases_not_noncases_gff_with_gene_names.tsv"

mapping = {}
with open(map_tsv) as f:
    next(f)
    for line in f:
        gene, gene_name = line.rstrip("\n").split("\t")
        mapping[gene] = gene_name

with open(vep_tsv) as fin, open(out_tsv, "w") as fout:
    gene_col = None

    for line in fin:
        if line.startswith("##"):
            fout.write(line)
            continue

        if line.startswith("#"):
            header = line.rstrip("\n").lstrip("#").split("\t")
            gene_col = header.index("Gene")
            fout.write("#" + "\t".join(header + ["Gene_name"]) + "\n")
            break

    for line in fin:
        fields = line.rstrip("\n").split("\t")
        gene_id = fields[gene_col]
        gene_name = mapping.get(gene_id, "-")
        fout.write("\t".join(fields + [gene_name]) + "\n")

print(f"Wrote {out_tsv}")
PY
```

Extract missense variants
```
awk -F'\t' '
/^#/ {next}
$6 ~ /(^|,)missense_variant(,|$)/ && $16 ~ /^[0-9]+$/ && $17 ~ /^[A-Z]\/[A-Z]$/ {
  split($17,a,"/")
  print $1 "\t" $4 "\t" $8 "\t" a[1] $16 a[2]
}
' stillborn_homalt_cases_not_noncases_sift.tsv > missense_substitutions.tsv
```
```
awk -F'\t' '{print $1 "\t" $2 "\t" $3 "\t" $4 "\t" $8}' wagyu_missense_for_sift.tsv > missense_for_scoring.tsv
head missense_for_scoring.tsv
wc -l missense_for_scoring.tsv
```
Remove duplicate lines
```
awk '!seen[$0]++' wagyu_missense_for_sift.tsv > wagyu_missense_for_sift_unique.tsv
wc -l wagyu_missense_for_sift_unique.tsv
```

Make the scoring file

```
awk -F'\t' '{print $1 "\t" $2 "\t" $3 "\t" $4 "\t" $8}' wagyu_missense_for_sift_unique.tsv > missense_for_scoring.tsv
wc -l missense_for_scoring.tsv
head missense_for_scoring.tsv

```

Download peptide FASTA

```
wget https://ftp.ensembl.org/pub/release-115/fasta/bos_taurus_wagyu/pep/Bos_taurus_wagyu.ASM4028618v1.pep.all.fa.gz
```

Inspect FASTA Headers

```
python - <<'PY'
import gzip

fname = "Bos_taurus_wagyu.ASM4028618v1.pep.all.fa.gz"
with gzip.open(fname, "rt") as f:
    n = 0
    for line in f:
        if line.startswith(">"):
            print(line.rstrip())
            n += 1
            if n >= 10:
                break
PY
```

Build a Peptide Index

```
python - <<'PY'
import gzip
import re

pep_fa = "Bos_taurus_wagyu.ASM4028618v1.pep.all.fa.gz"
out_tsv = "wagyu_peptide_index.tsv"

id_patterns = {
    "transcript": re.compile(r'(ENSBTAT\d+)'),
    "gene": re.compile(r'(ENSBTAG\d+)'),
    "protein": re.compile(r'(ENSBTAP\d+)')
}

with gzip.open(pep_fa, "rt") as f, open(out_tsv, "w") as out:
    out.write("header\ttranscript_id\tgene_id\tprotein_id\tsequence_length\n")
    header = None
    seq = []

    def flush_record(h, s):
        if h is None:
            return
        s = "".join(s)
        tx = id_patterns["transcript"].search(h)
        gn = id_patterns["gene"].search(h)
        pr = id_patterns["protein"].search(h)
        out.write(
            f"{h}\t"
            f"{tx.group(1) if tx else '-'}\t"
            f"{gn.group(1) if gn else '-'}\t"
            f"{pr.group(1) if pr else '-'}\t"
            f"{len(s)}\n"
        )

    for line in f:
        line = line.rstrip()
        if line.startswith(">"):
            flush_record(header, seq)
            header = line[1:]
            seq = []
        else:
            seq.append(line)

    flush_record(header, seq)

print(f"Wrote {out_tsv}")
PY
```

Check how many missense rows map to peptide sequences

```
python - <<'PY'
missense = "missense_for_scoring_unique.tsv"
pep_idx = "wagyu_peptide_index.tsv"

pep_txs = set()
with open(pep_idx) as f:
    next(f)
    for line in f:
        fields = line.rstrip("\n").split("\t")
        pep_txs.add(fields[1])

total = 0
matched = 0
with open(missense) as f:
    for line in f:
        fields = line.rstrip("\n").split("\t")
        tx = fields[3]
        total += 1
        if tx in pep_txs:
            matched += 1

print("Missense rows:", total)
print("Matched transcript IDs:", matched)
PY
```
Write per-transcript FASTA and substitutions files

```
python - <<'PY'
import gzip
import re
from collections import defaultdict
from pathlib import Path

missense_tsv = "wagyu_missense_for_sift_unique.tsv"
pep_fa = "Bos_taurus_wagyu.ASM4028618v1.pep.all.fa.gz"
outdir = Path("sift_input")
outdir.mkdir(exist_ok=True)

tx_re = re.compile(r'(ENSBTAT\d+)')

seqs = {}
with gzip.open(pep_fa, "rt") as f:
    header = None
    seq = []

    def flush(h, s):
        if h is None:
            return
        m = tx_re.search(h)
        if m:
            seqs[m.group(1)] = "".join(s)

    for line in f:
        line = line.rstrip()
        if line.startswith(">"):
            flush(header, seq)
            header = line[1:]
            seq = []
        else:
            seq.append(line)
    flush(header, seq)

subs_by_tx = defaultdict(list)
with open(missense_tsv) as f:
    for line in f:
        fields = line.rstrip("\n").split("\t")
        variant_id = fields[0]
        location = fields[1]
        gene_id = fields[2]
        tx = fields[3]
        subst = fields[7]
        gene_name = fields[8]

        if tx in seqs:
            subs_by_tx[tx].append((subst, variant_id, location, gene_id, gene_name))

summary = outdir / "sift_batches.tsv"
with open(summary, "w") as summary_out:
    summary_out.write("transcript_id\tfasta_file\tsubstitution_file\tn_substitutions\n")

    for tx, entries in subs_by_tx.items():
        fasta_file = outdir / f"{tx}.fa"
        subst_file = outdir / f"{tx}.subs.txt"

        with open(fasta_file, "w") as fa:
            fa.write(f">{tx}\n")
            seq = seqs[tx]
            for i in range(0, len(seq), 60):
                fa.write(seq[i:i+60] + "\n")

        seen = set()
        with open(subst_file, "w") as sf:
            for subst, variant_id, location, gene_id, gene_name in entries:
                if subst not in seen:
                    sf.write(subst + "\n")
                    seen.add(subst)

        summary_out.write(f"{tx}\t{fasta_file}\t{subst_file}\t{len(seen)}\n")

print(f"Wrote batch files to {outdir}")
PY
```

Validate substitutions against the protein sequences

```
python - <<'PY'
from pathlib import Path

summary = Path("sift_input/sift_batches.tsv")

def read_fasta(path):
    seq = []
    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                continue
            seq.append(line.strip())
    return "".join(seq)

bad = 0
checked = 0

with open(summary) as f:
    next(f)
    for line in f:
        tx, fasta_file, subst_file, n = line.rstrip("\n").split("\t")
        seq = read_fasta(fasta_file)
        L = len(seq)

        with open(subst_file) as sf:
            for s in sf:
                s = s.strip()
                if not s:
                    continue
                ref = s[0]
                pos = int(s[1:-1])
                checked += 1
                if pos < 1 or pos > L:
                    print("Position out of range:", tx, s, L)
                    bad += 1
                elif seq[pos-1] != ref:
                    print("Reference AA mismatch:", tx, s, "seq_has", seq[pos-1])
                    bad += 1

print("Checked:", checked)
print("Problems:", bad)
PY
```

Filter full unique missense table
```
awk -F'\t' '
BEGIN {
  OFS="\t"
  while ((getline < "exclude_bad_mt.tsv") > 0) bad[$1 FS $8]=1
}
!(($4 FS $8) in bad)
' wagyu_missense_for_sift_unique.tsv > wagyu_missense_for_sift_validated.tsv
```

Rebuild compact version

```
awk -F'\t' '{print $1 "\t" $2 "\t" $3 "\t" $4 "\t" $8}' wagyu_missense_for_sift_validated.tsv > missense_for_scoring_validated.tsv
```
Run SIFT

```
tail -n +2 sift_input/sift_batches.tsv | while IFS=$'\t' read -r tx fasta subst_file n; do
    echo "Running $tx ($n substitutions)"
    mkdir -p "sift_results/${tx}"
    sift4g \
      -q "$fasta" \
      -d Bos_taurus_wagyu.ASM4028618v1.pep.all.fa \
      --subst sift_input_subst \
      --out "sift_results/${tx}" \
      -t 4
done
```

SIFT Script

```
#!/bin/bash
set -euo pipefail

INPUT_TSV="sift_input/sift_batches.tsv"
DB_FASTA="Bos_taurus_wagyu.ASM4028618v1.pep.all.fa"
SUBST_DIR="sift_input_subst"
OUT_DIR="sift_results"
THREADS=4

mkdir -p "$OUT_DIR"

# Skip header and run one transcript at a time
TAIL_CMD=$(command -v tail)
"$TAIL_CMD" -n +2 "$INPUT_TSV" | while IFS=$'\t' read -r tx fasta subst_file n; do
    echo "[$(date '+%F %T')] Running $tx ($n substitutions)"
    mkdir -p "$OUT_DIR/$tx"

    # Skip completed jobs unless output is missing/empty
    if [[ -s "$OUT_DIR/$tx/${tx}.SIFTprediction" ]]; then
        echo "[$(date '+%F %T')] Skipping $tx (already completed)"
        continue
    fi

    sift4g \
      -q "$fasta" \
      -d "$DB_FASTA" \
      --subst "$SUBST_DIR" \
      --out "$OUT_DIR/$tx" \
      -t "$THREADS"

done

echo "[$(date '+%F %T')] All jobs finished."
```

Merge SIFT Outputs

```
python - <<'PY'
from pathlib import Path

out = "all_sift_predictions.tsv"
base = Path("sift_results")

with open(out, "w") as fout:
    fout.write("Transcript\tSubstitution\tPrediction\tScore\tMedianInfo\tNumSeqsAtPosition\tNumSequences\n")

    for pred_file in sorted(base.glob("*/*.SIFTprediction")):
        tx = pred_file.parent.name
        with open(pred_file) as f:
            for line in f:
                line = line.strip()
                if not line:
                    continue
                fout.write(f"{tx}\t{line}\n")

print(f"Wrote {out}")
PY
```
