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

Mapping

```
#!/bin/bash
#SBATCH -J 183M_bwa
#SBATCH --nodes=1
#SBATCH --cpus-per-task=16
#SBATCH --mem 36gb
#SBATCH -A ISAAC-UTK0204
#SBATCH -p long
#SBATCH -q long
#SBATCH -t 72:00:00


module load bwa
module load samtools/1.16.1-gcc

bwa mem -t 16 \
/lustre/isaac24/proj/UTK0204/evanberk/wagyu/data/wagyu_ref/GCA_040286185.1_UOA_Wagyu_1_genomic.fna  \
/lustre/isaac24/proj/UTK0204/evanberk/wagyu/stillborn/trim/trim_qsh/183M_t_1P.fastq \
/lustre/isaac24/proj/UTK0204/evanberk/wagyu/stillborn/trim/trim_qsh/183M_t_2P.fastq  \
| samtools sort -@ 3 -m 4G \
-o 183_wagyuref_sorted.bam
```

Index & Flagstat

```
#!/bin/bash
#SBATCH -J index_flagstat
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH -A ISAAC-UTK0204
#SBATCH -p short
#SBATCH -q short
#SBATCH -t 02:55:00


module load samtools/1.16.1-gcc
for bam in *sorted.bam
do
        samtools index "$bam"
        samtools flagstat "$bam" > "${bam%sorted.bam}.flagstat.txt"
done
```

Variant Calling (with sample name ID change)

```

#!/bin/bash
#SBATCH -J dv_wagyu_ref
#SBATCH --nodes=1
#SBATCH --ntasks=24
#SBATCH --mem=72GB
#SBATCH -A ISAAC-UTK0204
#SBATCH -p long
#SBATCH -q long
#SBATCH -t 72:00:00

for bam in /lustre/isaac24/proj/UTK0204/evanberk/wagyu/stillborn/wagyu_ref/map; do
    id=$(basename "${bam}" .bam )
    out_dir="/lustre/isaac24/scratch/evanberk/dv_wagyu_ref"
    intermediate_dir="${out_dir}/intermediate/${id}"
    mkdir -p "${intermediate_dir}"
    singularity exec --cleanenv /lustre/isaac24/proj/UTK0204/lmajeres/tools/deepvariant_latest.sif \
    run_deepvariant \
    --model_type=WGS \
    --vcf_stats_report=true \
    --postprocess_cpus=0 \
    --make_examples_extra_args='small_model_call_multiallelics=false' \
    --ref=/lustre/isaac24/proj/UTK0204/evanberk/wagyu/data/wagyu_ref/GCA_040286185.1_UOA_Wagyu_1_genomic.fna  \
    --sample_name=${id} \
    --reads=${bam} \
    --output_vcf=${out_dir}/vcf/${id}.vcf.gz \
    --output_gvcf=${out_dir}/gvcf/${id}.g.vcf.gz \
    --intermediate_results_dir ${intermediate_dir} \
    --num_shards=${SLURM_NTASKS}
done
