#!/bin/bash
# 1 kb bins over chr1-38, chrX and chrY of canFam4_plusY for cluster/sra-sv-keep.sh -> cnv_te/bins_1kb.bed
awk 'BEGIN{OFS="\t"} $1 ~ /^chr([0-9]+|X|Y)$/ {for(s=0; s<$2; s+=1000){e=s+1000; if(e>$2)e=$2; print $1, s, e}}' \
  canFam4_plusY.fa.fai > cnv_te/bins_1kb.bed
wc -l cnv_te/bins_1kb.bed
