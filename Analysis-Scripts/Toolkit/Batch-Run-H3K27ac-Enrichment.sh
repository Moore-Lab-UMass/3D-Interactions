#!/bin/bash

jid=$SLURM_ARRAY_TASK_ID

group=$1
control=$2
outputDir=$3

scriptDir=~/Projects/ENCODE/Encyclopedia/Version7/cCRE-Analysis
list=~/Lab/ENCODE/Encyclopedia/V7/Registry/V7-hg38/H3K27ac-List.txt
sigDir=~/Lab/ENCODE/Encyclopedia/V7/Registry/V7-hg38/signal-output

/bin/sleep   `/usr/bin/expr $RANDOM % 60`

mkdir -p /tmp/moorej3/$SLURM_JOBID"-"$jid
cd /tmp/moorej3/$SLURM_JOBID"-"$jid

mkdir -p $outputDir

d1=$(awk '{if (NR == '$jid') print $1"-"$2}' $list)
bio=$(awk '{if (NR == '$jid') print $3}' $list)

t1=$(wc -l $group | awk '{print $1}')
t2=$(wc -l $control | awk '{print $1-'$t1'}')

g1=$(awk 'FNR==NR {x[$4];next} ($1 in x)' $group $sigDir/$d1.txt | \
    awk '{if ($2 > 1.64) print $0}' | wc -l | awk '{print $0}')
g2=$(awk 'FNR==NR {x[$4];next} ($1 in x)' $control $sigDir/$d1.txt | \
    awk '{if ($2 > 1.64) print $0}' | wc -l | awk '{print $0-'$g1'}')

echo -e $bio "\t" $g1 "\t" $t1 "\t" $g2 "\t" $t2  "\t" $d1 > $d1.Summary.txt
mv $d1.Summary.txt $outputDir/

rm tmp.*
rm -r /tmp/moorej3/$SLURM_JOBID-$jid
