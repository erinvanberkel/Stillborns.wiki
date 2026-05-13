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