#!/bin/bash
#SBATCH -n 24 # Number of CPU cores
#SBATCH -N 1 # Ensure that all cores are on one machine

#SBATCH --mail-type=ALL # Type of email notification- BEGIN,END,FAIL,ALL
#SBATCH --mail-user=nimchu@ucsc.edu # Email to which notifications will be sent

#%Module
module load star/2.7.10b

# Setting directory for genome
DBDIR='/hb/groups/wang_lab/nick/Data/genome_2.7.10b'
WHITELIST='/hb/home/nimchu/wang/ref/3M-february-2018.txt'

OUTPUT=$1
for fq in /hb/groups/wang_lab/chuan/Data/qt9owy4jd/Un_DTSA1009/Project_ZWCY_L_Nova11997P_Yu/*R1*.fastq.gz


do
    sample=$(basename $fq _R1_001.fastq.gz)
    file=$(readlink -f $fq)
    path=${file%_R1_001.fastq.gz*}
    R1="$path"_R1_001.fastq.gz
    R2="$path"_R2_001.fastq.gz
    RESULT="$OUTPUT/$sample"
    sh star_align.sh $R1 $R2 $DBDIR $WHITELIST $RESULT
done
