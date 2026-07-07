Runs of homoxygosity amongst ultima/illumina/polled animals

```
awk '$1!="SAMPLE"{print $3}' stillborn_allchr_roh.froh.tsv | sort -g | awk '
> BEGIN{min=""; max=0; sum=0; n=0}
> {
>   if(min=="" || $1<min) min=$1;
>   if($1>max) max=$1;
>   sum+=$1;
>   a[n++]=$1
> }
> END{
>   if(n==0){print "No samples found"; exit}
>   if(n%2==1) med=a[int(n/2)];
>   else med=(a[n/2-1]+a[n/2])/2;
>   print "N =", n;
>   print "Min FROH =", min;
>   print "Median FROH =", med;
>   print "Mean FROH =", sum/n;
>   print "Max FROH =", max;
> }'
N = 123
Min FROH = 0.0411993
Median FROH = 0.310684
Mean FROH = 0.309381
Max FROH = 0.538226
```

ROHs over 1 Mb
```
awk 'NR>1{print $3}' stillborn_allchr_roh.froh_gt1mb.tsv | sort -g | awk '
> BEGIN{min=""; max=0; sum=0; n=0}
> {
>   if(min=="" || $1<min) min=$1;
>   if($1>max) max=$1;
>   sum+=$1;
>   a[n++]=$1
> }
> END{
>   if(n==0){print "No samples with ROH >1 Mb"; exit}
>   if(n%2==1) med=a[int(n/2)];
>   else med=(a[n/2-1]+a[n/2])/2;
>   print "N =", n;
>   print "Min FROH_GT1MB =", min;
>   print "Median FROH_GT1MB =", med;
>   print "Mean FROH_GT1MB =", sum/n;
>   print "Max FROH_GT1MB =", max;
> }'
N = 123
Min FROH_GT1MB = 0.00602746
Median FROH_GT1MB = 0.17062
Mean FROH_GT1MB = 0.174967
Max FROH_GT1MB = 0.538226
```

ROHs over 4 Mb
```
awk 'NR>1{print $3}' stillborn_allchr_roh.froh_gt4mb.tsv | sort -g | awk '
> BEGIN{min=""; max=0; sum=0; n=0}
> {
>   if(min=="" || $1<min) min=$1;
>   if($1>max) max=$1;
>   sum+=$1;
>   a[n++]=$1
> }
> END{
>   if(n==0){print "No samples with ROH >4 Mb"; exit}
>   if(n%2==1) med=a[int(n/2)];
>   else med=(a[n/2-1]+a[n/2])/2;
>   print "N =", n;
>   print "Min FROH_GT4MB =", min;
>   print "Median FROH_GT4MB =", med;
>   print "Mean FROH_GT4MB =", sum/n;
>   print "Max FROH_GT4MB =", max;
> }'
N = 123
Min FROH_GT4MB = 0.00294545
Median FROH_GT4MB = 0.116803
Mean FROH_GT4MB = 0.121382
Max FROH_GT4MB = 0.534733
```
Summary table

```
sort -k3,3gr stillborn_allchr_roh.froh_gt4mb.tsv | head
```


```
436714-UT_Beever_Waygu00K_96_61-Z0302-TWIST-1_wagyu_sorted      1528198789      0.534733        91
A1_P_sorted     812713256       0.284377        73
436714-UT_Beever_Waygu00K_962-Z0297-TWIST-12_wagyu_sorted       765601025       0.267892        70
21P_wagyuref_sorted     753301109       0.263588        66
8P_wagyuref_sorted      735779256       0.257457        70
436714-UT_Beever_Waygu00K_96_85-Z0304-TWIST-1_wagyu_sorted      695313878       0.243298        60
A2_wagyu_ref_sorted     639261030       0.223684        61
9194_wagyuref_sorted    599169666       0.209656        67
436714-UT_Beever_Waygu00K_96_6-Z0297-TWIST-6_wagyu_sorted       595270704       0.208292        72
436714-UT_Beever_Waygu00K_96_58-Z0301-TWIST-10_wagyu_sorted     582546225       0.203839        53
```

Top ROH Samples
```
(base) [evanberk@login2 roh]$ grep -v '^SAMPLE' stillborn_allchr_roh.froh.tsv | sort -k3,3gr | head
```

Bp in ROH | FROH | Number of ROH

```
436714-UT_Beever_Waygu00K_96_61-Z0302-TWIST-1_wagyu_sorted      1583459389      0.554069        98
A1_P_sorted     1362192719      0.476646        4331
8P_wagyuref_sorted      1349382596      0.472163        4345
21P_wagyuref_sorted     1306981910      0.457327        4449
A2_wagyu_ref_sorted     1273925473      0.44576 4744
9194_wagyuref_sorted    1244680876      0.435527        4472
436714-UT_Beever_Waygu00K_96_6-Z0297-TWIST-6_wagyu_sorted       1200738951      0.420151        2997
B2_wagyuref_sorted      1193189302      0.41751 4842
436714-UT_Beever_Waygu00K_96_85-Z0304-TWIST-1_wagyu_sorted      1159055289      0.405566        1922
15P_wagyuref_sorted     1153118640      0.403488        4983
```