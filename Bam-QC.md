````for bam in $(cat bam_list.txt); do
    sample=$(basename $bam .bam)
    outdir="/lustre/isaac24/scratch/evanberk/dv_variantcalling/qc/${sample}"
    mkdir -p $outdir

    echo "Processing $sample ..."

    # 2a. Basic flagstat stats
    samtools flagstat $bam > $outdir/${sample}_flagstat.txt

    # 2b. Mapping and base quality stats
    samtools stats $bam > $outdir/${sample}.stats
    plot-bamstats -p $outdir/plot $outdir/${sample}.stats

    # 2c. Picard alignment summary
    java -jar picard.jar CollectAlignmentSummaryMetrics \
        R=/path/to/reference.fa \
        I=$bam \
        O=$outdir/${sample}_alignment_metrics.txt

    # 2d. Picard insert size metrics
    java -jar picard.jar CollectInsertSizeMetrics \
        I=$bam \
        O=$outdir/${sample}_insert_metrics.txt \
        H=$outdir/${sample}_insert_metrics.pdf \
        M=0.5

done

Grab all of the genotypes at a specific location

```
bcftools query \
>   -r NC_037346.1:43124989 \
>   -f '[%SAMPLE\t%GT]\n' \
>   stillborn_glnexus_run_1_19_removed_filt_cases_noncases.bcf
```