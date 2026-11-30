#!/bin/bash
#SBATCH --job-name=blast_v2
#SBATCH --partition=cpu-dedicated
#SBATCH --account=dedicated-cpu@cirad-default
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=blast_v2_%j.log
# v2: max_target_seqs 5000 (best hit not truncated), full subject title in output, no -parse_seqids, md5 checks.
set -euo pipefail
module load bioinfo-ifb
module load blast/2.17.0
cd "$SLURM_SUBMIT_DIR"
mkdir -p v2 && cd v2
md5sum ../candidates_all.fasta ../ReferenceResistanceGenes.fasta.gz ../PutativeResistanceGenes.fasta.gz ../pasrga_positive.fasta > inputs.md5
zcat ../ReferenceResistanceGenes.fasta.gz ../PutativeResistanceGenes.fasta.gz > prgdb.fasta
grep -c '>' prgdb.fasta > prgdb.nseq
makeblastdb -in prgdb.fasta -dbtype prot -out db_prgdb -title PRGdb_v3_all
makeblastdb -in ../pasrga_positive.fasta -dbtype prot -out db_pasrga -title PASRGA_positive
F="6 qseqid sseqid stitle pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen"
for D in prgdb pasrga; do
  blastp -query ../candidates_all.fasta -db db_$D -evalue 1e-5 -max_target_seqs 5000 -num_threads 4 -outfmt "$F" -out blast_${D}_v2.tsv
done
blastp -version > blast_version.txt
rm prgdb.fasta
md5sum blast_*_v2.tsv > outputs.md5
wc -l blast_*_v2.tsv
echo DONE
