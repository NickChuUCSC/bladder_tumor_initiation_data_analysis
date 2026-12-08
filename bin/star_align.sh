#!/bin/bash

STAR \
    --genomeDir $3 \
    --runThreadN 12\
    --readFilesCommand zcat \
    --readFilesIn $2 $1 \
    --outSAMunmapped Within \
    --soloType CB_UMI_Simple \
    --soloCBstart 1 \
    --soloUMIstart 17 \
    --soloCBlen 16 \
    --soloUMIlen 12 \
    --soloBarcodeReadLength 0 \
    --soloCBwhitelist  $4\
    --clipAdapterType CellRanger4 \
    --outFilterScoreMin 30 \
    --soloCBmatchWLtype 1MM_multi_Nbase_pseudocounts \
    --soloUMIfiltering MultiGeneUMI_CR \
    --soloUMIdedup 1MM_CR \
    --outFileNamePrefix $5
