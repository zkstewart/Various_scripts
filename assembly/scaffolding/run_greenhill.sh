#!/bin/bash -l
#PBS -N 292gh
#PBS -l walltime=48:00:00
#PBS -l mem=160G
#PBS -l ncpus=14
#PBS -P ULJQSK8720

cd $PBS_O_WORKDIR

#conda activate greenhill

####

# Specify the greenhill install location
GREENHILL=/home/stewarz2/various_programs/GreenHill/src

# Specify the genome location
GENOMEFASTA=/work/ePGL/genomes/citrus/superior/292/292.both_hap.fasta

# Specify reads files
HICR1=/work/ePGL/sequencing/dna/nanopore/citrus/NGS_743/292/hic/NGS743_292_S1.trimmed_1P.fq.gz
HICR2=/work/ePGL/sequencing/dna/nanopore/citrus/NGS_743/292/hic/NGS743_292_S1.trimmed_2P.fq.gz
NANOPORE=/work/ePGL/sequencing/dna/nanopore/citrus/NGS_743/292/fastq_corrected/output/292_corrected_reads.fasta
#NANOPORE=/work/ePGL/sequencing/dna/nanopore/citrus/NGS_743/292/fastq/292.min5000.fastq

#HICR1=tmp1.fq.gz
#HICR2=tmp2.fq.gz

# Specify computational parameters
CPUS=14

# Specify prefix for output files
PREFIX=292

####

# First run
greenhill \
-cph ${GENOMEFASTA} \
-p ${NANOPORE} \
-HIC ${HICR1} ${HICR2} \
-t ${CPUS} \
-o ${PREFIX}

# Resume a failed run after mincing
#${GREENHILL}/greenhill \
#-c 292_minced_nonBubble.fa \
#-b 292_minced_primaryBubble.fa 292_minced_secondaryBubble.fa \
#-p ${NANOPORE} \
#-HIC ${HICR1} ${HICR2} \
#-t ${CPUS} \
#-o ${PREFIX}
