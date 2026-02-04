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
