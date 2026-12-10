#Jill Moore
#UMass Chan
#October 2026


workingDir=~/Moore-Lab/Papers/3D-Genome

list=$workingDir/0_Reference-Set-Up/Master-Biosample-Experiment-List.txt
registryDir=/home/moorej3/Lab/ENCODE/Encyclopedia/V7/Registry/V7-hg38/
ccreDir=$registryDir/Cell-Type-Specific/Individual-Files
dataDir=/data/projects/encode/data/
scriptDir=~/GitHub/3D-Interactions/Analysis-Scripts/Toolkit

cd $workingDir/2_Promoter-Centric
mkdir -p Gene-Expression

for i in `seq 1 1 6`
do
    cell=$(awk '{if (NR == '$i') print $1}' $list | awk -F "_" '{print $3}')
    dnase=$(awk '{if (NR == '$i') print $9}' $list)
    grep PLS $ccreDir/$dnase*bed > tmp.pls

    rnaExp=$(awk '{if (NR == '$i') print $16}' $list)
    tsvs=$(awk '{if (NR == '$i') print $17}' $list | awk '{gsub(/;/,"\t");print}' )

    echo $cell

    echo "" > tmp.matrix
    for tsv in ${tsvs[@]}
    do
        awk '{print $1 "\t" $6}' $dataDir/$rnaExp/$tsv.tsv | paste tmp.matrix - > tmp.tmp
        mv tmp.tmp tmp.matrix
    done
    awk '{sum=0; for(i=2;i<=NF;i+=2) sum += $i; print $1 "\t" sum/(NF/2)}' tmp.matrix > tmp.rna-quants


    awk '{print $4 "\n" $5}' Promoter-Promoter-Pairs/$cell.P-P-Pairs.txt | sort -u > tmp.pp
    awk '{print $4}' Promoter-Enhancer-Pairs/$cell.P-E-Pairs.txt Promoter-CTCF-Pairs/$cell.P-C-Pairs.txt | \
	awk 'FNR==NR {x[$1];next} !($1 in x)' tmp.pp - | sort -u > tmp.pec
    awk 'FNR==NR {x[$4];next} ($1 in x)' tmp.pls $registryDir/PLS-Gene-List.hg38-V4.txt | awk '{print $2}' | \
	awk 'FNR==NR {x[$1];next} !($1 in x)' tmp.pp - | awk 'FNR==NR {x[$1];next} !($1 in x)' tmp.pec - | sort -u > tmp.none


    awk 'FNR==NR {x[$4];next} ($1 in x)' tmp.pls $registryDir/PLS-Gene-List.hg38-V4.txt | awk '{print $2}' > tmp.gene-set

    awk '{print $4 "\n" $5}' Promoter-Promoter-Pairs/$cell.P-P-Pairs.txt | awk 'FNR==NR {x[$1];next} ($1 in x)' - tmp.gene-set | \
	sort -u | awk '{print $1 "\t" "P"}' > tmp.1
    awk '{print $4 "\n" $5}' Promoter-Promoter-Pairs/$cell.P-P-Pairs.txt | awk 'FNR==NR {x[$1];next} !($1 in x)' - tmp.gene-set | \
	sort -u | awk '{print $1 "\t" "N"}' >> tmp.1

    awk '{print $4}' Promoter-Enhancer-Pairs/$cell.P-E-Pairs.txt | awk 'FNR==NR {x[$1];next} ($1 in x)' - tmp.1 | \
        sort -u | awk '{print $0 "\t" "E"}' > tmp.2
    awk '{print $4}' Promoter-Enhancer-Pairs/$cell.P-E-Pairs.txt | awk 'FNR==NR {x[$1];next} !($1 in x)' - tmp.1 | \
        sort -u | awk '{print $0 "\t" "N"}' >> tmp.2

    awk '{print $4}' Promoter-CTCF-Pairs/$cell.P-C-Pairs.txt | awk 'FNR==NR {x[$1];next} ($1 in x)' - tmp.2 | \
        sort -u | awk '{print $0 "\t" "C"}' > tmp.3
    awk '{print $4}' Promoter-CTCF-Pairs/$cell.P-C-Pairs.txt | awk 'FNR==NR {x[$1];next} !($1 in x)' - tmp.2 | \
        sort -u | awk '{print $0 "\t" "N"}' >> tmp.3

    awk -F "." 'FNR==NR {x[$1];next} ($1 in x)' tmp.3 tmp.rna-quants | grep -v "_PAR_Y" | sort -k1,1 > tmp.a
    awk -F "." 'FNR==NR {x[$1];next} ($1 in x)' tmp.rna-quants tmp.3 | sort -k1,1 > tmp.b

    paste tmp.a tmp.b > tmp.c
    
    Rscript $scriptDir/calculate-median.R | awk '{print "'$cell'" "\t" $5 "\t" $6 "\t" $7 "\t" $1 "\t" $8 "\t" $2 "\t" $3 "\t" $4}' >> running.expression


    onlyC=$(awk '{if ($4 == "N" && $5 == "N" && $6 == "C") print $0}' tmp.c | sort -k2,2rg | \
	    awk '{a[i++]=$2;}END {x=int((i+1)/2); if (x < (i+1)/2) print (a[x-1]+a[x])/2; else print a[x-1];}')
    PE=$(awk '{if ($4 != "N" || $5 != "N") print $0}' tmp.c | sort -k2,2rg | \
            awk '{a[i++]=$2;}END {x=int((i+1)/2); if (x < (i+1)/2) print (a[x-1]+a[x])/2; else print a[x-1];}')
    echo -e $cell "\t" $PE "\t" $onlyC >> running.medians

    mv tmp.c Gene-Expression/$cell-Expression-Values-Upset.txt

done


mv running.expression Summary-Gene-Expression-Upset.txt
mv running.medians Summary-Gene-Expression-Medians.txt
