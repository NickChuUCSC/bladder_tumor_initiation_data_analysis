#!/bin/bash
#SBATCH -n 1 # Number of cores
#SBATCH -N 1 # Ensure that all cores are on one machine

#SBATCH --mail-type=ALL # Type of email notification- BEGIN,END,FAIL,ALL
#SBATCH --mail-user=nimchu@ucsc.edu # Email to which notifications will be sent


module load star/2.7.10b

# Setting directory for genome
DBDIR='/hb/groups/wang_lab/nick/Data/genome_2.7.10b'
FASTA='/hb/groups/wang_lab/mouse_ref_genome_v39_withTomYFP/fasta/genome.fa'
GTF='/hb/groups/wang_lab/nick/gtf/genes.gtf'

STAR \
	--runMode genomeGenerate \
	--genomeDir $DBDIR \
	--genomeFastaFiles $FASTA \
	--sjdbGTFfile $GTF \
	--genomeSAsparseD 3 \
