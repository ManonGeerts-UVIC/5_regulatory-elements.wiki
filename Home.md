# 5. Distal regulatory activity

## Task 1
Create a folder regulatory_elements inside epigenomics_uvic. This will be the folder where you store all your subsequent results.

```
mkdir regulatory_elements
cd regulatory_elements
mkdir data analyses annotation
mkdir data/bed.files data/bigBed.files
```

## Task 2
Distal regulatory regions are usually found to be flanked by both H3K27ac and H3K4me1. From your starting catalogue of open regions in each tissue, select those that overlap peaks of H3K27ac AND H3K4me1 in the corresponding tissue. You will get a list of candidate distal regulatory elements for each tissue. How many are they?

1. get peak signal files for H3K4me1 and H3K27ac


```
#!/bin/bash

for mark in H3K4me1 H3K27ac
do

	echo -e "\n\t\t\t\t" $mark...
	echo -e "\n=========================================================================\n"

	### store ID number

	grep -F $mark ../ChIP-seq/metadata.tsv |\
		grep -F bigBed_narrowPeak |\
		grep -F pseudoreplicated_peaks |\
		grep -F GRCh38 |\
		awk 'BEGIN{FS=OFS="\t"}{print $1, $10, $22}' |\
		sort -k2,2 -k1,1r |\
		sort -k2,2 -u > analyses/bigBedpeaks.$mark.ids.txt

	### download bigBed and convert to bed

	cut -f1 analyses/bigBedpeaks.$mark.ids.txt | while read filename
	do
		#echo $filename
		wget -P data/bigBed.files/ "https://www.encodeproject.org/files/$filename/@@download/$filename.bigBed"
		bigBedToBed data/bigBed.files/$filename.bigBed data/bed.files/$filename.bed
	done

	### check if download is ok

	../bin/selectRows.sh <(cut -f1 analyses/bigBedpeaks.$mark.ids.txt) ../ChIP-seq/metadata.tsv | cut -f1,45 > data/bigBed.files/tmp
	cat data/bigBed.files/tmp | while read filename original_md5sum
	do
		md5sum data/bigBed.files/$filename.bigBed | awk -v filename=$filename -v original_md5sum="$original_md5sum" 'BEGIN{FS=" "; OFS="\t"}{print filename, original_md5sum, $1}'
	done >> data/bigBed.files/md5sum.txt
	
done 
awk '$2!=$3' data/bigBed.files/md5sum.txt
```

2. intersection analysis
We want to find ATAC-peaks that intersect with peaks for the two marks. Therefor I used the ATAC-peaks file as query (-a) and the H3K4me1 and H3K27ac-peak files as db (-b). Additional options that were used:
* -wa:	write the original entry in A for each overlap 
* -wb:	write the original entry in B for each overlap 
* -u:	write the original A entry _once_ if _any_ overlaps found in B

--> write full ATAC-peaks, only once, from start to end if H3K4me1 and H3K27ac-peak is overlapping. 

```
bedtools intersect -a ../ATAC-seq/analyses/peaks.analysis/peaks.outside.gene.body.sigmoid_colon.ATAC.txt \
	-b data/bed.files/ENCFF724ZOF.bed data/bed.files/ENCFF872UHN.bed -wa -wb -u |\
	sort | wc -l
```

> 20600

```
bedtools intersect -a ../ATAC-seq/analyses/peaks.analysis/peaks.outside.gene.body.stomach.ATAC.txt \
	-b data/bed.files/ENCFF844XRN.bed data/bed.files/ENCFF977LBD.bed -wa -wb -u |\
	sort | wc -l
```

> 18028

## Task 3
Focus on regulatory elements that are located on chromosome 1 (hint: to parse a file based on the value of a specific column, have a look at what we did here), and generate a file regulatory.elements.starts.tsv that contains the name of the regulatory region (i.e. the name of the original ATAC-seq peak) and the start (5') coordinate of the region.

```
bedtools intersect -a ../ATAC-seq/analyses/peaks.analysis/peaks.outside.gene.body.sigmoid_colon.ATAC.txt \
	-b data/bed.files/ENCFF724ZOF.bed data/bed.files/ENCFF872UHN.bed -wa -wb -u | sort |\
	awk '$1=="chr1" {print $4,$2}' > analyses/regulatory.elements.starts.chr1.sigmoid_colon.tsv
bedtools intersect -a ../ATAC-seq/analyses/peaks.analysis/peaks.outside.gene.body.stomach.ATAC.txt \
	-b data/bed.files/ENCFF844XRN.bed data/bed.files/ENCFF977LBD.bed -wa -wb -u | sort |\
	awk '$1=="chr1" {print $4,$2}' > analyses/regulatory.elements.starts.chr1.stomach.tsv
```

## Task 4
Focus on protein-coding genes located on chromosome 1. From the BED file of gene body coordinates that you generated here, prepare a tab-separated file called gene.starts.tsv which will store the name of the gene in the first column, and the start coordinate of the gene on the second column (REMEMBER: for genes located on the minus strand, the start coordinate will be at the 3'). 

```
awk 'BEGIN{FS=OFS="\t"} $1=="chr1" {if ($6=="+"){start=$2} else {start=$3}; print $4, start}' \
	../ATAC-seq/annotation/gencode.v24.protein.coding.gene.body.bed > gene.starts.chr1.tsv
```

## Task 5
Download or copy this python script inside the epigenomics_uvic/bin folder. This script takes as input two distinct arguments: 1) --input corresponds to the file gene.starts.tsv (i.e. the file you generated in Task #4); 2) --start corresponds to the 5' coordinate of a regulatory element. Complete the python script so that for a given coordinate --start the script returns the closest gene, the start of the gene and the distance of the regulatory element. 

````
#!/usr/bin/env python


#************
# LIBRARIES *
#************

import sys
from optparse import OptionParser


#*****************
# OPTION PARSING *
#*****************

parser = OptionParser()
parser.add_option("-i", "--input", dest="input")
parser.add_option("-s", "--start", dest="start")
options, args = parser.parse_args()

open_input = open(options.input)
enhancer_start = int(options.start)


#********
# BEGIN *
#********

x=1000000 # set maximum distance to 1 Mb
selectedGene="" # initialize the gene as empty
selectedGeneStart=0 # initialize the start coordinate of the gene as empty

for line in open_input.readlines(): # for each line in the input file
	gene, y = line.strip().split('\t') # split the line into two columns based on a tab 
	position = int(y) # define a variable called position that correspond to the integer of the start of the gene
	abs_val = abs(position - enhancer_start) # compute the absolute value of the difference between position and enhancer_start

	if abs_val < x: # if this absolute value is lower than x
		x = abs_val # this value will now be your current x
		selectedGene = gene # save gene as selectedGene
		selectedGeneStart = position # save position as selectedGeneStart

````

````
python ../bin/get.distance.py --input annotation/gene.starts.chr1.tsv --start 980000
````
> ENSG00000187642.9	982093	2093

## Task 6 
For each regulatory element contained in the file regulatory.elements.starts.tsv, retrieve the closest gene and the distance to the closest gene using the python script you created above. Use the command below as a starting point:

````
for tissue in stomach sigmoid_colon
do 
	cat analyses/regulatory.elements.starts.chr1.$tissue.tsv | while read element start
	do 
		python ../bin/get.distance.py --input annotation/gene.starts.chr1.tsv --start $start 
	done > analyses/regulatoryElements.genes.distances.$tissue.tsv
done
````

## Task 7 
Use R to compute the mean and the median of the distances stored in regulatoryElements.genes.distances.tsv.

````
#!/usr/bin/env Rscript

args <- commandArgs()
file = args[6]

calc <- function(file) {
  ave <- mean(read.table(file, sep="\t")[,3])
  mdn <- median(read.table(file, sep="\t")[,3])
  return(list("average" = ave, "median" = mdn))
}

calc(file)
````

````
chmod +x calc.R
for tissue in stomach sigmoid_colon
do 
	echo $tissue
	echo '--------------'
	./calc.R analyses/regulatoryElements.genes.distances.$tissue.tsv
done
````

> stomach
> --------------
> $average  
> [1] 54805.9

> $median  
> [1] 29458

> sigmoid_colon
> --------------
> $average  
> [1] 74264.49

> $median  
[1] 353> 08