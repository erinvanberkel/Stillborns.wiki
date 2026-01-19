Index the new reference for bwa

```
module load bwa

bwa index \
/lustre/isaac24/proj/UTK0204/evanberk/wagyu/data/wagyu_ref/GCA_040286185.1_UOA_Wagyu_1_genomic.fna
```

Samtools index for downstream DeepVariant

```
module load samtools
samtools faidx \
/lustre/isaac24/proj/UTK0204/evanberk/wagyu/data/wagyu_ref/GCA_040286185.1_UOA_Wagyu_1_genomic.fna
```
