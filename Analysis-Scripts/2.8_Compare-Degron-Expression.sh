#Jill Moore
#UMass Chan
#October 2026

workingDir=~/Moore-Lab/Papers/3D-Genome
list=$workingDir/0_Reference-Set-Up/Degron-Interaction-List.txt

cd $workingDir/2_Promoter-Centric/Degron-Expression

group=$1 #P-P, P-E, P-C
total=$(wc -l $list | awk '{print $1}')
for j in `seq 1 1 $total`
do
    control1=$(awk '{if (NR == '$j') print $2}' $list)
    degron1=$(awk '{if (NR == '$j') print $3}' $list)

    control2=$(awk '{if (NR == '$j') print $4}' $list)
    degron2=$(awk '{if (NR == '$j') print $5}' $list)

    control3=$(awk '{if (NR == '$j') print $6}' $list)
    degron3=$(awk '{if (NR == '$j') print $7}' $list)

    target=$(awk '{if (NR == '$j') print $1}' $list)

    awk '{if ($7 > 5 || $7 == ".") print $1 "\t" $2 "\t" $3 "\t" $4 "\t" $5 "\t" $6}' Raw/$control1.bedpe Raw/$control2.bedpe Raw/$control3.bedpe > tmp.c
    awk '{if ($7 > 5 || $7 == ".") print $1 "\t" $2 "\t" $3 "\t" $4 "\t" $5 "\t" $6}' Raw/$degron1.bedpe Raw/$degron2.bedpe Raw/$degron3.bedpe > tmp.d

    cat $workingDir/2_Promoter-Centric/Promoter-Centric-Annotations/HCT116.Promoter-Links.txt | grep $group | \
      awk '{print $1 "\t" $2 "\t" $3 "\t" $4 "\t" $5 "\t" $6 "\t" $7 "__" $8 "__" $9}' | \
      bedtools pairtopair -a stdin -b tmp.c | awk '{print $1 "\t" $2 "\t" $3 "\t" $4 "\t" $5 "\t" $6 "\t" $7}' | \
      bedtools pairtopair -a stdin -b tmp.d > tmp.remaining
    cat $workingDir/2_Promoter-Centric/Promoter-Centric-Annotations/HCT116.Promoter-Links.txt | grep $group | \
      awk '{print $1 "\t" $2 "\t" $3 "\t" $4 "\t" $5 "\t" $6 "\t" $7 "__" $8 "__" $9}' | \
      bedtools pairtopair -a stdin -b tmp.c | awk 'FNR==NR {x[$1$2$3$4$5$6$7];next} !($1$2$3$4$5$6$7 in x)' tmp.remaining - > tmp.missing

awk 'FNR==NR {x[$7];next} ($3 in x)' tmp.missing $workingDir/2_Promoter-Centric/Promoter-*-Pairs/HCT116.$group-Pairs.txt | awk '{print $4}' | sort -u > gene.missing
awk 'FNR==NR {x[$7];next} ($3 in x)' tmp.remaining $workingDir/2_Promoter-Centric/Promoter-*-Pairs/HCT116.$group-Pairs.txt | awk '{print $4}' | sort -u > gene.remaining
awk 'FNR==NR {x[$1];next} ($1 in x)' gene.remaining gene.missing > gene.mix
awk 'FNR==NR {x[$1];next} !($1 in x)' gene.mix gene.remaining > gene.only-remaining
awk 'FNR==NR {x[$1];next} !($1 in x)' gene.mix gene.missing > gene.only-missing

awk -F "." 'FNR==NR {x[$1];next} ($1 in x)' gene.only-remaining $workingDir/0_Reference-Set-Up/Degron-Bru/BRU-$target.DESeq2.txt | \
    awk '{if ($2 > 10) print $1 "\t" $3 "\t" "remaining"}' > BRU.$group-$target-All
awk -F "." 'FNR==NR {x[$1];next} ($1 in x)' gene.missing $workingDir/0_Reference-Set-Up/Degron-Bru/BRU-$target.DESeq2.txt | \
    awk '{if ($2 > 10) print $1 "\t" $3 "\t" "missing"}' >> BRU.$group-$target-All

remain=$(awk -F "." 'FNR==NR {x[$1];next} ($1 in x)' gene.only-remaining $workingDir/0_Reference-Set-Up/Degron-Bru/BRU-$target.DESeq2.txt | \
	awk '{if ($2 > 10) print $1 "\t" $3 "\t" "remaining"}' | sort -k2,2rg | \
	awk '{a[i++]=$2;}END {x=int((i+1)/2); if (x < (i+1)/2) print (a[x-1]+a[x])/2; else print a[x-1];}')
missing=$(awk -F "." 'FNR==NR {x[$1];next} ($1 in x)' gene.missing $workingDir/0_Reference-Set-Up/Degron-Bru/BRU-$target.DESeq2.txt | \
	awk '{if ($2 > 10) print $1 "\t" $3 "\t" "missing"}' | sort -k2,2rg | \
        awk '{a[i++]=$2;}END {x=int((i+1)/2); if (x < (i+1)/2) print (a[x-1]+a[x])/2; else print a[x-1];}')

echo -e $group "\t" $target "\t" $remain "\t" $missing >> running.out

done    

mv running.out Summary-Degron-Expression.$group.txt
rm tmp.* gene.*
