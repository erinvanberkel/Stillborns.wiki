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

Trim

```#!/bin/bash
#SBATCH -J trim_loop
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH -A ACF-UTK0171
#SBATCH -p condo-trowan1
#SBATCH -q condo
#SBATCH -t 48:00:00

module load trimmomatic

DATA_DIR="/lustre/isaac24/proj/UTK0204/evanberk/wagyu/data/horned_wagyu"

for R1 in "$DATA_DIR"/*_R1_001.fastq.gz
do
    ID=$(basename "$R1" _R1_001.fastq.gz)
    R2="$DATA_DIR/${ID}_R2_001.fastq.gz"

    if [[ ! -f "$R2" ]]; then
        echo "WARNING: missing R2 for $ID, skipping"
        continue
    fi

    # Extract "183M"
    SAMPLE=$(echo "$ID" | cut -d'_' -f2)

    BASEOUT="${SAMPLE}_t.fastq"

    trimmomatic PE -threads 8 \
      "$R1" "$R2" \
      -baseout "$BASEOUT" \
      -summary "${SAMPLE}_t_stats.txt" \
      HEADCROP:1 \
      ILLUMINACLIP:/lustre/isaac24/proj/UTK0204/evanberk/wagyu/stillborn/trim/adapters.fa:2:30:10 \
      LEADING:28 \
      SLIDINGWINDOW:15:28 \
      MINLEN:75
done
```
FastQC

```
#!/bin/bash
#SBATCH -J All_fastqc
#SBATCH --nodes=1
#SBATCH --cpus-per-task=3
#SBATCH -A ISAAC-UTK0204
#SBATCH -p campus
#SBATCH -q campus
#SBATCH -t 24:00:00

module load fastqc

fastqc --threads 3 /lustre/isaac24/scratch/evanberk/stillborn/ultima_trim_files/trim3/*.fastq.gz
```

MultiQC

```
#!/bin/bash
#SBATCH -J multiqc
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH -A ACF-UTK0171
#SBATCH -p condo-trowan1
#SBATCH -q condo
#SBATCH -t 50:00:00

function multiqc() {
    singularity exec docker://multiqc/multiqc:latest multiqc "${@}"
}

multiqc . -o multiqc_report_test -n wagyu_multiqc_test.html
```
Generates a folder with multiqc associated files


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
```

GLnexus


```
#!/bin/bash
#SBATCH -J gl_nexus
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem 350GB
#SBATCH -A ACF-UTK0171
#SBATCH -p condo-trowan1
#SBATCH -q condo
#SBATCH -t 24:00:00


singularity exec --cleanenv /lustre/isaac24/proj/UTK0204/lmajeres/tools/glnexus_v1.4.1.sif \
glnexus_cli --config DeepVariant \
--dir /lustre/isaac24/scratch/evanberk/stillborn_wagyuref/glnexus1 \
-m 350GB \
-a \
/lustre/isaac24/scratch/evanberk/dv_wagyu_ref/gvcf/*_wagyuref_sorted.g.vcf.gz > stillborn_glnexus_run_2_18_wagyuref.bcf
```


Filter hom nonref cases


```
#!/bin/bash
#SBATCH -J hom_nonref
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem 25GB
#SBATCH -A ACF-UTK0171
#SBATCH -p condo-trowan1
#SBATCH -q condo
#SBATCH -t 01:00:00

module load bcftools
bcftools view -Ob -i 'GT[2]="AA" && GT[3]="AA" && GT[5]="AA" && GT[6]="AA" && GT[7]="AA" && GT[8]="AA" && GT[9]="AA" && GT[10]="AA" && GT[11]="AA" && $
bcftools view -H hom_nonref_cases.bcf | wc -l
```


Filter out hom nonref controls


```
#!/bin/bash
#SBATCH -J filt_cases_noncases
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem 25GB
#SBATCH -A ACF-UTK0171
#SBATCH -p condo-trowan1
#SBATCH -q condo
#SBATCH -t 01:00:00

module load bcftools
bcftools view -Ob -i 'GT[0]!="AA" && GT[1]!="AA" && GT[4]!="AA" && GT[12]!="AA" && GT[13]!="AA" && GT[15]!="AA" && GT[16]!="AA" && GT[18]!="AA" && GT[$
bcftools view -H filt-cases-noncases.bcf | wc -l
```
