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

