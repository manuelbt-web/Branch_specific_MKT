#!/bin/bash
#SBATCH --job-name=blast_prg_asrg
#SBATCH --partition=cpu-dedicated
#SBATCH --account=dedicated-cpu@cirad-default
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=blast_%j.log
# BLASTp of the 173 mktbranch candidates (speltoides + mutica) against PRGdb 4.0 (reference + putative PRGs)
# and the PASRGA/PlantASRG stress-resistance proteins (Zenodo 10.5281/zenodo.17172764, label != 5).
# Filtering (identity >= 65, alignment >= 50, best hit by lowest E-value) is done afterwards, locally.
set -euo pipefail
module load bioinfo-ifb
module load blast/2.17.0
cd "$SLURM_SUBMIT_DIR"
zcat ReferenceResistanceGenes.fasta.gz PutativeResistanceGenes.fasta.gz > prgdb.fasta
makeblastdb -in prgdb.fasta -dbtype prot -out db_prgdb -parse_seqids 2>/dev/null || makeblastdb -in prgdb.fasta -dbtype prot -out db_prgdb
makeblastdb -in pasrga_positive.fasta -dbtype prot -out db_pasrga
F="6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen"
blastp -query candidates_all.fasta -db db_prgdb  -evalue 1e-5 -max_target_seqs 50 -num_threads 4 -outfmt "$F" -out blast_prgdb.tsv
blastp -query candidates_all.fasta -db db_pasrga -evalue 1e-5 -max_target_seqs 50 -num_threads 4 -outfmt "$F" -out blast_pasrga.tsv
blastp -version > blast_version.txt
wc -l blast_prgdb.tsv blast_pasrga.tsv
echo DONE
