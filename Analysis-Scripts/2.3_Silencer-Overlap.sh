#Jill Moore
#UMass Chan
#July 2026

workingDir=~/Moore-Lab/Papers/3D-Genome

list=$workingDir/0_Reference-Set-Up/Master-Biosample-Experiment-List.txt
registryDir=/home/moorej3/Lab/ENCODE/Encyclopedia/V7/Registry/V7-hg38/
ccreDir=$registryDir/Cell-Type-Specific/Individual-Files
dataDir=/data/projects/encode/data/

silencers=$1

cd $workingDir/2_Promoter-Centric

rm -f running.out
for i in `seq 1 1 6`
do
    rm -f running.out1 running.out2
    cell=$(awk '{if (NR == '$i') print $1}' $list | awk -F "_" '{print $3}')
    dnase=$(awk '{if (NR == '$i') print $9}' $list)
    allE=$(grep dELS $ccreDir/$dnase*bed | wc -l | awk '{print $1}')

    echo $cell

    totalE=$(awk '{print $1}' $workingDir/2_Promoter-Centric/Promoter-Enhancer-Pairs/$cell.P-E-Pairs.txt | sort -u | wc -l | awk '{print $1}')
    archE=$(awk '{if ($0 ~ /CTCF-Anchor/) print $1}' $workingDir/2_Promoter-Centric/Promoter-Enhancer-Pairs/$cell.P-E-Pairs.txt | sort -u | wc -l | awk '{print $1}')

    awk 'FNR==NR {x[$5];next} ($1 in x)' $silencers $workingDir/2_Promoter-Centric/Promoter-All-Pairs/$cell.P-All-Pairs.txt > tmp.out
    total=$(awk '{print $1}' tmp.out | sort -u | wc -l | awk '{print $1}')

    grep CTCF-Anchors tmp.out | awk '{print $1}' | sort -u | wc -l | awk '{print "'$cell'" "\t" $1 "\t" "'$total'" "\t" $1/'$total' "\t" "'$archE'" "\t" "'$totalE'" "\t" "'$archE'"/"'$totalE'"}' >> running.out


done

mv running.out Silencer-Summary.txt

rm -f tmp*
