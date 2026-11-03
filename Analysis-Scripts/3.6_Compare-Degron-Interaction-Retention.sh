#Jill Moore
#UMass Chan
#October 2026


workingDir=~/Moore-Lab/Papers/3D-Genome
list=$workingDir/0_Reference-Set-Up/Degron-Interaction-List.txt

cd $workingDir/3_Candidate-Architectural/Degron-Interaction-Retention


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
    echo $target

    awk '{if ($7 > 5 || $7 == ".") print $1 "\t" $2 "\t" $3 "\t" $4 "\t" $5 "\t" $6}' $workingDir/2_Promoter-Centric/Degron-Expression/Raw/$control1.bedpe $workingDir/2_Promoter-Centric/Degron-Expression/Raw/$control2.bedpe $workingDir/2_Promoter-Centric/Degron-Expression/Raw/$control3.bedpe > tmp.c
    awk '{if ($7 > 5 || $7 == ".") print $1 "\t" $2 "\t" $3 "\t" $4 "\t" $5 "\t" $6}' $workingDir/2_Promoter-Centric/Degron-Expression/Raw/$degron1.bedpe $workingDir/2_Promoter-Centric/Degron-Expression/Raw/$degron2.bedpe $workingDir/2_Promoter-Centric/Degron-Expression/Raw/$degron3.bedpe > tmp.d

    endNo=$(grep -v CTCF-Anchors $workingDir/2_Promoter-Centric/Promoter-Centric-Annotations/HCT116.Promoter-Links.txt | grep $group | \
      awk '{print $1 "\t" $2 "\t" $3 "\t" $4 "\t" $5 "\t" $6 "\t" $7 "__" $8}' | \
      bedtools pairtopair -a stdin -b tmp.c | awk '{print $1 "\t" $2 "\t" $3 "\t" $4 "\t" $5 "\t" $6 "\t" $7}' | \
      bedtools pairtopair -a stdin -b tmp.d | awk '{print $7}' | sort -u | wc -l | awk '{print $1}')
    endArch=$(grep CTCF-Anchors $workingDir/2_Promoter-Centric/Promoter-Centric-Annotations/HCT116.Promoter-Links.txt | grep $group | \
      awk '{print $1 "\t" $2 "\t" $3 "\t" $4 "\t" $5 "\t" $6 "\t" $7 "__" $8}' | \
      bedtools pairtopair -a stdin -b tmp.c | awk '{print $1 "\t" $2 "\t" $3 "\t" $4 "\t" $5 "\t" $6 "\t" $7}' | \
      bedtools pairtopair -a stdin -b tmp.d | awk '{print $7}' | sort -u | wc -l | awk '{print $1}')


    startNo=$(grep -v CTCF-Anchors $workingDir/2_Promoter-Centric/Promoter-Centric-Annotations/HCT116.Promoter-Links.txt | grep $group | 
	awk '{print $1 "\t" $2 "\t" $3 "\t" $4 "\t" $5 "\t" $6 "\t" $7 "__" $8}' | \
        bedtools pairtopair -a stdin -b tmp.c | awk '{print $7}' | sort -u | wc -l | awk '{print $1}')
    startArch=$(grep CTCF-Anchors $workingDir/2_Promoter-Centric/Promoter-Centric-Annotations/HCT116.Promoter-Links.txt | grep $group | \
	awk '{print $1 "\t" $2 "\t" $3 "\t" $4 "\t" $5 "\t" $6 "\t" $7 "__" $8}' | \
        bedtools pairtopair -a stdin -b tmp.c | awk '{print $7}' | sort -u | wc -l | awk '{print $1}')

    echo -e $target "\t" $startNo "\t" $endNo "\t" $startArch "\t" $endArch >> running.summary

done    

mv running.summary Summary-Degron-Interaction-Retention.$group.txt

rm tmp.*

