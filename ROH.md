Runs of homoxygosity amongst ultima/illumina/polled animals

```
awk '$1!="SAMPLE"{print $3}' stillborn_allchr_roh.froh.tsv | sort -g | awk '
> BEGIN{min=""; max=0; sum=0; n=0}
> {
>   if(min=="" || $1<min) min=$1;
>   if($1>max) max=$1;
>   sum+=$1;
>   a[n++]=$1
> }
> END{
>   if(n==0){print "No samples found"; exit}
>   if(n%2==1) med=a[int(n/2)];
>   else med=(a[n/2-1]+a[n/2])/2;
>   print "N =", n;
>   print "Min FROH =", min;
>   print "Median FROH =", med;
>   print "Mean FROH =", sum/n;
>   print "Max FROH =", max;
> }'
N = 123
Min FROH = 0.0411993
Median FROH = 0.310684
Mean FROH = 0.309381
Max FROH = 0.538226
```

ROHs over 1 Mb
```
awk 'NR>1{print $3}' stillborn_allchr_roh.froh_gt1mb.tsv | sort -g | awk '
> BEGIN{min=""; max=0; sum=0; n=0}
> {
>   if(min=="" || $1<min) min=$1;
>   if($1>max) max=$1;
>   sum+=$1;
>   a[n++]=$1
> }
> END{
>   if(n==0){print "No samples with ROH >1 Mb"; exit}
>   if(n%2==1) med=a[int(n/2)];
>   else med=(a[n/2-1]+a[n/2])/2;
>   print "N =", n;
>   print "Min FROH_GT1MB =", min;
>   print "Median FROH_GT1MB =", med;
>   print "Mean FROH_GT1MB =", sum/n;
>   print "Max FROH_GT1MB =", max;
> }'
N = 123
Min FROH_GT1MB = 0.00602746
Median FROH_GT1MB = 0.17062
Mean FROH_GT1MB = 0.174967
Max FROH_GT1MB = 0.538226
```

ROHs over 4 Mb
```
awk 'NR>1{print $3}' stillborn_allchr_roh.froh_gt4mb.tsv | sort -g | awk '
> BEGIN{min=""; max=0; sum=0; n=0}
> {
>   if(min=="" || $1<min) min=$1;
>   if($1>max) max=$1;
>   sum+=$1;
>   a[n++]=$1
> }
> END{
>   if(n==0){print "No samples with ROH >4 Mb"; exit}
>   if(n%2==1) med=a[int(n/2)];
>   else med=(a[n/2-1]+a[n/2])/2;
>   print "N =", n;
>   print "Min FROH_GT4MB =", min;
>   print "Median FROH_GT4MB =", med;
>   print "Mean FROH_GT4MB =", sum/n;
>   print "Max FROH_GT4MB =", max;
> }'
N = 123
Min FROH_GT4MB = 0.00294545
Median FROH_GT4MB = 0.116803
Mean FROH_GT4MB = 0.121382
Max FROH_GT4MB = 0.534733
```
Summary table

```
sort -k3,3gr stillborn_allchr_roh.froh_gt4mb.tsv | head
```


```
436714-UT_Beever_Waygu00K_96_61-Z0302-TWIST-1_wagyu_sorted      1528198789      0.534733        91
A1_P_sorted     812713256       0.284377        73
436714-UT_Beever_Waygu00K_962-Z0297-TWIST-12_wagyu_sorted       765601025       0.267892        70
21P_wagyuref_sorted     753301109       0.263588        66
8P_wagyuref_sorted      735779256       0.257457        70
436714-UT_Beever_Waygu00K_96_85-Z0304-TWIST-1_wagyu_sorted      695313878       0.243298        60
A2_wagyu_ref_sorted     639261030       0.223684        61
9194_wagyuref_sorted    599169666       0.209656        67
436714-UT_Beever_Waygu00K_96_6-Z0297-TWIST-6_wagyu_sorted       595270704       0.208292        72
436714-UT_Beever_Waygu00K_96_58-Z0301-TWIST-10_wagyu_sorted     582546225       0.203839        53
```

Top ROH Samples
```
(base) [evanberk@login2 roh]$ grep -v '^SAMPLE' stillborn_allchr_roh.froh.tsv | sort -k3,3gr | head
```

Bp in ROH | FROH | Number of ROH

```
436714-UT_Beever_Waygu00K_96_61-Z0302-TWIST-1_wagyu_sorted      1583459389      0.554069        98
A1_P_sorted     1362192719      0.476646        4331
8P_wagyuref_sorted      1349382596      0.472163        4345
21P_wagyuref_sorted     1306981910      0.457327        4449
A2_wagyu_ref_sorted     1273925473      0.44576 4744
9194_wagyuref_sorted    1244680876      0.435527        4472
436714-UT_Beever_Waygu00K_96_6-Z0297-TWIST-6_wagyu_sorted       1200738951      0.420151        2997
B2_wagyuref_sorted      1193189302      0.41751 4842
436714-UT_Beever_Waygu00K_96_85-Z0304-TWIST-1_wagyu_sorted      1159055289      0.405566        1922
15P_wagyuref_sorted     1153118640      0.403488        4983
```


PLINK Script
```
#!/usr/bin/env bash
set -euo pipefail

# Usage:
#   bash plink_roh_pipeline.sh input.bcf outprefix
# Example:
#   bash plink_roh_pipeline.sh stillborn_allchr_roh.autosomes.snps.bcf stillborn

INPUT_BCF="${1:?Provide input BCF}"
OUT="${2:-stillborn}"
THREADS="${THREADS:-4}"
CHR_SET="${CHR_SET:-29}"

# QC / ROH tuning parameters
GENO="${GENO:-0.02}"
MIND_INITIAL="${MIND_INITIAL:-0.20}"
MIND_FINAL="${MIND_FINAL:-0.03}"
MAF="${MAF:-0.05}"
PRUNE_WINDOW="${PRUNE_WINDOW:-50}"
PRUNE_STEP="${PRUNE_STEP:-5}"
PRUNE_R2="${PRUNE_R2:-0.2}"
ROH_SNP="${ROH_SNP:-50}"
ROH_KB="${ROH_KB:-1000}"
ROH_DENSITY="${ROH_DENSITY:-50}"
ROH_GAP="${ROH_GAP:-1000}"
ROH_WINDOW_SNP="${ROH_WINDOW_SNP:-50}"
ROH_WINDOW_HET="${ROH_WINDOW_HET:-1}"
ROH_WINDOW_MISSING="${ROH_WINDOW_MISSING:-5}"
ROH_WINDOW_THRESHOLD="${ROH_WINDOW_THRESHOLD:-0.05}"

module load anaconda3
conda activate /lustre/isaac24/scratch/evanberk/envs/plink

# 1) Import BCF to PLINK2 format.
plink2 \
  --threads "${THREADS}" \
  --bcf "${INPUT_BCF}" \
  --vcf-half-call missing \
  --snps-only just-acgt \
  --max-alleles 2 \
  --set-all-var-ids @:#:\$r:\$a \
  --make-pgen \
  --out "${OUT}_autosomes"

# 2) Initial QC with a loose sample-missingness filter.
plink2 \
  --threads "${THREADS}" \
  --pfile "${OUT}_autosomes" \
  --chr-set "${CHR_SET}" \
  --geno "${GENO}" \
  --mind "${MIND_INITIAL}" \
  --maf "${MAF}" \
  --make-pgen \
  --out "${OUT}_qc_mind20"

# 3) Optional sample-missingness report on the QC set.
plink2 \
  --threads "${THREADS}" \
  --pfile "${OUT}_qc_mind20" \
  --chr-set "${CHR_SET}" \
  --missing sample-only \
  --out "${OUT}_qc_mind20_missing"

# 4) Final sample filter after bad variants have been removed.
plink2 \
  --threads "${THREADS}" \
  --pfile "${OUT}_qc_mind20" \
  --chr-set "${CHR_SET}" \
  --mind "${MIND_FINAL}" \
  --make-pgen \
  --out "${OUT}_qc_final"

# 5) LD pruning for heterozygosity-based inbreeding estimation.
plink2 \
  --threads "${THREADS}" \
  --pfile "${OUT}_qc_final" \
  --chr-set "${CHR_SET}" \
  --indep-pairwise "${PRUNE_WINDOW}" "${PRUNE_STEP}" "${PRUNE_R2}" \
  --out "${OUT}_qc_final"

plink2 \
  --threads "${THREADS}" \
  --pfile "${OUT}_qc_final" \
  --chr-set "${CHR_SET}" \
  --extract "${OUT}_qc_final.prune.in" \
  --make-pgen \
  --out "${OUT}_qc_final_pruned"

# 6) Heterozygosity-based inbreeding coefficient.
plink2 \
  --threads "${THREADS}" \
  --pfile "${OUT}_qc_final_pruned" \
  --chr-set "${CHR_SET}" \
  --het \
  --out "${OUT}_inbreeding"

# 7) Convert the unpruned QC set to PLINK 1 format for ROH.
plink2 \
  --threads "${THREADS}" \
  --pfile "${OUT}_qc_final" \
  --chr-set "${CHR_SET}" \
  --make-bed \
  --out "${OUT}_qc_final"

# 8) ROH calling on the unpruned QC set.
plink \
  --bfile "${OUT}_qc_final" \
  --chr-set "${CHR_SET}" \
  --allow-extra-chr \
  --homozyg \
  --homozyg-snp "${ROH_SNP}" \
  --homozyg-kb "${ROH_KB}" \
  --homozyg-density "${ROH_DENSITY}" \
  --homozyg-gap "${ROH_GAP}" \
  --homozyg-window-snp "${ROH_WINDOW_SNP}" \
  --homozyg-window-het "${ROH_WINDOW_HET}" \
  --homozyg-window-missing "${ROH_WINDOW_MISSING}" \
  --homozyg-window-threshold "${ROH_WINDOW_THRESHOLD}" \
  --out "${OUT}_roh"

echo "Done. Key outputs:"
echo "  ${OUT}_inbreeding.het"
echo "  ${OUT}_roh.hom"
echo "  ${OUT}_roh.hom.indiv"
echo "  ${OUT}_roh.hom.summary"
```

ROH Islands

```
#Extract sample names from whole BCF then grab their ROHs
awk 'NR==FNR {keep[$1]=1; next} NR==1 || ($2 in keep)' sample_names.txt ../stillborn_roh.hom > selected_samples.roh.hom

#Convert to bed file
awk 'NR>1 {print $4 "\t" ($7-1) "\t" $8 "\t" $2}' selected_samples.roh.hom > selected_samples_roh.bed

Bedtools method
#Sort in chromosome order
sort -k1,1 -k2,2n selected_samples_roh.bed > selected_samples_roh_sorted.bed

#Merge the regions
bedtools merge \
  -i selected_samples_roh_sorted.bed \
  -c 4 \
  -o distinct,count_distinct > selected_samples_roh_islands.bed

#Clean up the gene accessions file in case there are any negative values in coordinates
awk 'BEGIN{OFS="\t"} {start=$2-1; if (start<0) start=0; name=($5=="." ? $4 : $5); print $1, start, $3, name}' \
>   /lustre/isaac24/scratch/evanberk/vep/ensembl-vep/ensembl_genes_accessions.bed \
>   > /lustre/isaac24/scratch/evanberk/vep/ensembl-vep/ensembl_genes_accessions_clean.bed

(base) [evanberk@login2 polled]$ awk '$2 < 0' /lustre/isaac24/scratch/evanberk/vep/ensembl-vep/ensembl_genes_accessions_clean.bed | head

#Overlap with gene names
bedtools intersect \
>   -a selected_samples_roh_sorted.bed \
>   -b /lustre/isaac24/scratch/evanberk/vep/ensembl-vep/ensembl_genes_accessions_clean.bed \
>   -wa -wb > roh_gene_overlap.tsv


bedtools intersect -a /lustre/isaac24/scratch/evanberk/vep/ensembl-vep/ensembl_genes_accessions_clean.bed -b selected_samples_roh_islands.bed -wa -wb > gene_sample_roh_overlap.tsv

awk '{
  gene=$4; sample=$8;
  key=gene FS sample;
  seen[key]=1
}
END {
  for (k in seen) {
    split(k,a,FS);
    gene_count[a[1]]++
  }
  for (g in gene_count) {
    print g "\t" gene_count[g]
  }
}' gene_sample_roh_overlap.tsv | sort -k2,2nr > genes_by_roh_sample_count.tsv
```