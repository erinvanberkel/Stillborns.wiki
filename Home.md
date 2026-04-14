Welcome to the Stillborns wiki!

Original file location: /lustre/isaac24/proj/UTK0204/UTKGenomicsCoreSequencingData/250131_A01770_0094_BHT22JDSXC/UTK0204_jbeever_SplitLane_S4_250131/fastq


Trim the fastq files


    #!/bin/bash
    #SBATCH -J trim-184M
    #SBATCH --nodes=1
    #SBATCH --cpus-per-task=8
    #SBATCH --mem 16GB
    #SBATCH -A ISAAC-UTK0204
    #SBATCH -p campus
    #SBATCH -q campus
    #SBATCH -t 24:00:00

    module load trimmomatic

    for fastq1 in /lustre/isaac24/proj/UTK0204/evanberk/wagyu/data/horned_wagyu/WGSBeever_184M_A2_S9_L001_R*_001.fastq.gz
    do
            # set the FASTQ2 file name from the FASTQ1 path
            fastq2="${fastq1/_R1_/_R2_}"

            # check that FASTQ files exist
            ls "${fastq1}"
            ls "${fastq2}"

            ID=$( basename $fastq1  )
            outID=$( basename $ID | cut -d_ -f 3,6  )
            echo "ID: ${ID}"
            echo "outID: ${outID}"
            echo "Run trimmomatic:"
            trimmomatic PE -threads 8 -summary $outID.stats $fastq1 $fastq2  -baseout $outID'_t'.fastq.gz \
                    HEADCROP:1 ILLUMINACLIP:adapters.fa:2:30:10 LEADING:28 SLIDINGWINDOW:15:28 MINLEN:75

        done

After mapping:
Look at the coverage

     for file in *.bam; do
>     samtools idxstats "$file" | awk -vreadlen=150 '
>         {
>             len += $2
>             nreads += $3
>         }
>         END {
>             printf "%s\tEstimated coverage: %.2fx\n", FILENAME, nreads * readlen * 2 / len
>         }
>     ' FILENAME="$file"
> done

This doesn't have to be scheduled unless you want the file to save. Make sure to keep track of the number of mapped and unmapped reads and the number of reads lost to trimming.

````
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
/lustre/isaac24/proj/UTK0204/evanberk/wagyu/data/GCF_002263795.3_ARS-UCD2.0_genomic.fna \
/lustre/isaac24/proj/UTK0204/evanberk/wagyu/stillborn/trim/183M_R1_t_1P.fastq \
/lustre/isaac24/proj/UTK0204/evanberk/wagyu/stillborn/trim/183M_R1_t_2P.fastq \
| samtools sort -@ 3 -m 4G \
-o 183_sorted.bam
```

Use this to get a spreadsheet with the coverage and number of reads   

    #!/bin/bash
    #SBATCH -J readcount
    #SBATCH --nodes=1
    #SBATCH --cpus-per-task=1
    #SBATCH -A ISAAC-UTK0204
    #SBATCH -p short
    #SBATCH -q short
    #SBATCH -t 02:55:00

    echo -e "Filename\tTotal_Reads\tMapped_Reads\tUnmapped_Reads" > bam_read_counts.tsv

    # Loop through all BAM files
    for bam in *.bam; do
        total=$(samtools view -c "$bam")
        mapped=$(samtools view -c -F 4 "$bam")
        unmapped=$((total - mapped))
        echo -e "${bam}\t${total}\t${mapped}\t${unmapped}" >> bam_read_counts.tsv
    done


Add or Replace Read Groups and Samtools Index 

    #!/bin/bash
    #SBATCH -J 183_RG
    #SBATCH --nodes=1
    #SBATCH --cpus-per-task=1
    #SBATCH --mem 4GB
    #SBATCH -A ISAAC-UTK0204
    #SBATCH -p campus
    #SBATCH -q campus
    #SBATCH -t 09:55:00


    module load gatk/4.2.2.0 Python/3.9.10-gcc

    gatk \
    AddOrReplaceReadGroups \
        --INPUT 183_sorted.bam \
        --OUTPUT 183_sorted.RG.bam  \
        --RGSM 183 \
        --RGLB 183 \
        --RGPL ILLUMINA \
        --RGPU 183

    module load samtools/1.16.1-gcc
    samtools index 183_sorted.RG.bam

GATK Haplotype Caller

    #!/bin/bash
    #SBATCH -J 183_gatk
    #SBATCH --nodes=1
    #SBATCH --cpus-per-task=4
    #SBATCH --mem 16GB
    #SBATCH -A ISAAC-UTK0204
    #SBATCH -p campus
    #SBATCH -q campus
    #SBATCH -t 09:55:00

    module load gatk/4.2.2.0 Python/3.9.10-gcc
    gatk \
        --java-options "-Xmx4G" \
        HaplotypeCaller \
        -R /lustre/isaac24/proj/UTK0204/evanberk/wagyu/data/GCF_002263795.3_ARS-UCD2.0_genomic.fna  \
        -I 183_sorted.RG.bam \
        -O 183.vcf \
        -bamout 183.RG.realigned.bam \
  
Genomics DB Import

    
    #!/bin/bash
    #SBATCH -J genomicsdb
    #SBATCH --nodes=1
    #SBATCH --cpus-per-task=4
    #SBATCH --mem 64GB
    #SBATCH -A ISAAC-UTK0204
    #SBATCH -p long
    #SBATCH -q long
    #SBATCH -t 72:00:00

    module load gatk/4.2.2.0 Python/3.9.10-gcc

    gatk --java-options "-Xmx48g -Xms48g" GenomicsDBImport \
         --sample-name-map cohort.sample_map \
         --genomicsdb-workspace-path genomics_db \
         --tmp-dir /lustre/isaac24/scratch/evanberk/genomicdb_temp \
         --batch-size 80 \
         --reader-threads 8 \
         -L chrom.list

To run faster: increase batch size, increase memory, split chromosomes

Cohort Sample Map:
    183     /lustre/isaac24/proj/UTK0204/evanberk/wagyu/stillborn/gatk/gvcf/183.g.vcf
    184     /lustre/isaac24/proj/UTK0204/evanberk/wagyu/stillborn/gatk/gvcf/184.g.vcf
    191     /lustre/isaac24/proj/UTK0204/evanberk/wagyu/stillborn/gatk/gvcf/191.g.vcf
    204     /lustre/isaac24/proj/UTK0204/evanberk/wagyu/stillborn/gatk/gvcf/204.g.vcf
    205     /lustre/isaac24/proj/UTK0204/evanberk/wagyu/stillborn/gatk/gvcf/205.g.vcf
    207     /lustre/isaac24/proj/UTK0204/evanberk/wagyu/stillborn/gatk/gvcf/207.g.vcf
    208     /lustre/isaac24/proj/UTK0204/evanberk/wagyu/stillborn/gatk/gvcf/208.g.vcf
    209     /lustre/isaac24/proj/UTK0204/evanberk/wagyu/stillborn/gatk/gvcf/209.g.vcf
    213     /lustre/isaac24/proj/UTK0204/evanberk/wagyu/stillborn/gatk/gvcf/213.g.vcf
    14P     /lustre/isaac24/proj/UTK0204/evanberk/wagyu/polled/gatk/14P.g.vcf
    15P     /lustre/isaac24/proj/UTK0204/evanberk/wagyu/polled/gatk/15P.g.vcf
    18P     /lustre/isaac24/proj/UTK0204/evanberk/wagyu/polled/gatk/18P.g.vcf
    21P     /lustre/isaac24/proj/UTK0204/evanberk/wagyu/polled/gatk/21P.g.vcf
    2P      /lustre/isaac24/proj/UTK0204/evanberk/wagyu/polled/gatk/2P.g.vcf
    5P      /lustre/isaac24/proj/UTK0204/evanberk/wagyu/polled/gatk/5P.g.vcf
    8P      /lustre/isaac24/proj/UTK0204/evanberk/wagyu/polled/gatk/8P.g.vcf


Genotype GVCFs

    #!/bin/bash
    #SBATCH -J genotype_gvcfs
    #SBATCH --nodes=1
    #SBATCH --cpus-per-task=6
    #SBATCH --mem 64GB
    #SBATCH -A ISAAC-UTK0204
    #SBATCH -p long
    #SBATCH -q long
    #SBATCH -t 72:00:00

    module load gatk/4.2.2.0 Python/3.9.10-gcc

    gatk --java-options "-Xmx16g" GenotypeGVCFs \
       -R  /lustre/isaac24/proj/UTK0204/evanberk/wagyu/data/GCF_002263795.3_ARS-UCD2.0_genomic.fna \
       -V gendb://genomics_db \
       -O stillborn_genotypegvcfs.vcf.gz```
   

Select Variants

```bash
#!/bin/bash
#SBATCH -J splitVCF
#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH -A ISAAC-UTK0204
#SBATCH -p condo-ut-genomics
#SBATCH -q genomics
#SBATCH -t 24:00:00

module load gatk
module load Python/3.9.10-gcc

gatk SelectVariants \
    -V /lustre/isaac24/proj/UTK0204/evanberk/wagyu/stillborn/gatk/genomicdb/stillborn_genotypegvcfs.vcf.gz \
    -select-type SNP \
    -O stillborn_SNP.vcf.gz

gatk SelectVariants \
    -V /lustre/isaac24/proj/UTK0204/evanberk/wagyu/stillborn/gatk/genomicdb/stillborn_genotypegvcfs.vcf.gz \
    -select-type INDEL \
    -O stillborn_INDEL.vcf.gz
```


Variant Filtration

```bash
#SBATCH -J filter
#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH -A ISAAC-UTK0204
#SBATCH -p condo-ut-genomics
#SBATCH -q genomics
#SBATCH -t 24:00:00

module load gatk
module load Python/3.9.10-gcc

gatk VariantFiltration \
    -V stillborn_SNP.vcf.gz \
    -filter "QD < 5.0" --filter-name "QD5" \
    -filter "SOR > 2.5" --filter-name "SOR2.5" \
    -filter "FS > 20.0" --filter-name "FS20" \
    -filter "MQ < 50.0" --filter-name "MQ50" \
    -O stillborn_filtSNP.vcf.gz

gatk VariantFiltration \
    -V stillborn_INDEL.vcf.gz \
    -filter "QD < 5.0" --filter-name "QD5" \
    -filter "FS > 20.0" --filter-name "FS20" \
    -O stillborn_filtINDEL.vcf.gz
```

Number of Variants after Joint Calling

```
#!/bin/bash
#SBATCH -J view
#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH -A ISAAC-UTK0204
#SBATCH -p short
#SBATCH -q short
#SBATCH -t 1:00:00

module load bcftools/1.19-gcc

bcftools view -H all_filt_variants.vcf.gz | wc -l
```

```
#!/bin/bash
#SBATCH -J deepvariant_controls_2
#SBATCH --nodes=1
#SBATCH --ntasks=24
#SBATCH --mem=72GB
#SBATCH -A ISAAC-UTK0204
#SBATCH -p long
#SBATCH -q long
#SBATCH -t 72:00:00

for bam in /lustre/isaac24/proj/UTK0204/evanberk/wagyu/polled2/markdups/*markdups.bam ; do
    id=$(basename "${bam}" .bam )
    out_dir="/lustre/isaac24/scratch/evanberk/dv_variantcalling"
    intermediate_dir="${out_dir}/intermediate/${id}"
    mkdir -p "${intermediate_dir}"
    singularity exec --cleanenv /lustre/isaac24/proj/UTK0204/lmajeres/tools/deepvariant_latest.sif \
    run_deepvariant \
    --model_type=WGS \
    --vcf_stats_report=true \
    --postprocess_cpus=0 \
    --make_examples_extra_args='small_model_call_multiallelics=false' \
    --ref=/lustre/isaac24/proj/UTK0204/evanberk/wagyu/data/GCF_002263795.3_ARS-UCD2.0_genomic.fna \
    --reads=${bam} \
    --output_vcf=${out_dir}/vcf/${id}.vcf.gz \
    --output_gvcf=${out_dir}/gvcf/${id}.g.vcf.gz \
    --intermediate_results_dir ${intermediate_dir} \
    --num_shards=${SLURM_NTASKS}
done
```
Grab all of the genotypes at a specific location

```
bcftools query \
>   -r NC_037346.1:43124989 \
>   -f '[%SAMPLE\t%GT]\n' \
>   stillborn_glnexus_run_1_19_removed_filt_cases_noncases.bcf
```


In case the bcfs need to be reheaded

```
for f in /lustre/isaac24/scratch/evanberk/dv_variantcalling/gvcf/*_markdups.g.vcf.gz
do
    # extract the sample name from the filename (everything before "_markdups")
    sample=$(basename "$f" | cut -d'_' -f1)

    # make a new fixed file
    out=${f/_markdups.g.vcf.gz/_fixed.g.vcf.gz}

    echo "Fixing $f -> $out with sample name $sample"

    # reheader into new file
    bcftools reheader -s <(echo $sample) "$f" -o "$out"

    # index the new file
    bcftools index -f "$out"
done

```