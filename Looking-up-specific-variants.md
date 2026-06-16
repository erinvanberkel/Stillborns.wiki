Prints a list of the alleles for each sample in a file
```
bcftools query \
>   -r CM079979.1:102676674-102676674 \
>   -f '%CHROM\t%POS\t%REF\t%ALT[\n%SAMPLE\t%TGT]\n' \
>   stillborn_allchr.bcf
```

