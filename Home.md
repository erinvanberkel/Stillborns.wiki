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
