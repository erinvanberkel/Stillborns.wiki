Welcome to the Stillborns wiki!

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
   
