
PREFIX=14Q056

set1="C.murc_hap1_01_h1 C.murc_hap1_02_h2 C.murc_hap1_03_h2 C.murc_hap1_04_h1 C.murc_hap1_05_h2 C.murc_hap1_06_h2 C.murc_hap1_07_h2 C.murc_hap1_08_h2 C.murc_hap1_09_h1"
set2="C.murc_hap1_01_h2 C.murc_hap1_02_h1 C.murc_hap1_03_h1 C.murc_hap1_04_h2 C.murc_hap1_05_h1 C.murc_hap1_06_h1 C.murc_hap1_07_h1 C.murc_hap1_08_h1 C.murc_hap1_09_h2"

# Change {1..2} and SETS=() below to however many haplotypes and sets you have

####

SETS=("${set1}" "${set2}")

mkdir -p tmp

for i in {1..2}; do

INDEX=$((i - 1));
SET=${SETS[INDEX]};

annotarium fasta grabber \
-i 15_final_raw/${PREFIX}.final.fasta \
-s ${SET} \
-o tmp/hap${i}.fasta;

annotarium fasta rename \
-i tmp/hap${i}.fasta \
-o ${PREFIX}.hap${i}.fasta \
--format chr{i}

done
