BWA Array

```
#!/bin/bash
#SBATCH -J wagyu_bwa_array
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=36gb
#SBATCH -A ACF-UTK0171
#SBATCH -p condo-trowan1
#SBATCH -q condo
#SBATCH -t 196:00:00
#SBATCH --array=0-96%3   # <-- adjust based on number of files

module load bwa
module load samtools/1.16.1-gcc

REF=/lustre/isaac24/proj/UTK0204/evanberk/wagyu/data/wagyu_ref/GCA_040286185.1_UOA_Wagyu_1_genomic.fna

# build array of fastq files
readarray -t fq_files < <(printf "%s\n" ../trim3/*00K*_R1.fastq.gz_trimmed_test2.fastq.gz)

# select file based on SLURM task ID
fq="${fq_files[${SLURM_ARRAY_TASK_ID:-0}]}"

# extract sample name
sample=$(basename "$fq" _R1.fastq.gz_trimmed_test2.fastq.gz)

echo "Processing $sample"

# output bam
out_bam="${sample}_wagyu_sorted.bam"

# skip if bam already exists
if [[ -f "$out_bam" ]]; then
    echo "Skipping $sample (BAM already exists)"
    exit 0
fi

# run bwa + samtools
bwa mem -t 6 "$REF" "$fq" \
    | samtools sort -@ 2 -m 3G -O bam \
    -o "$out_bam"

samtools index -@ 2 "$out_bam"
```

