# Pairwise alignment tool for global and local alignments
# This script takes a query sequence and aligns it with other sequences
# Provides the highest scoring global and local alignments

from Bio.Align import PairwiseAligner
from Bio.SeqIO import parse

target_file = "target.fasta.txt"
query_file = "query.fasta.txt"

records = list(parse(target_file, "fasta"))
query = next(parse(query_file, "fasta"))

# Initialise scores
aligner = PairwiseAligner()
aligner.match_score = 1
aligner.mismatch_score = -2
aligner.open_gap_score = -4
aligner.extend_gap_score = -2

# Global Alignment
print("="*40,"BEST GLOBAL ALIGNMENT","="*40)
aligner.mode = "global"
best_score_g = 0.0
for record in records:
    global_alignment = aligner.align(query.seq,record.seq)[0]
    if global_alignment.score>best_score_g:
        best_record_g = record.id
        best_score_g = global_alignment.score
        best_alignment_g = global_alignment

print("\nTarget ID: ",best_record_g)
print("Query ID: ",query.id)
print("Score: ",best_score_g)
print("\n",best_alignment_g)

# Local Alignment
print()
print("="*40,"BEST LOCAL ALIGNMENT","="*40)
aligner.mode = "local"
best_score_l = 0.0
for record in records:
    local_alignment = aligner.align(query.seq,record.seq)[0]
    if local_alignment.score>best_score_l:
        best_record_l = record.id
        best_score_l = local_alignment.score
        best_alignment_l = local_alignment

print("\nTarget ID: ",best_record_l)
print("Query ID: ",query.id)
print("Score ID: ",best_score_l)
print("\n",best_alignment_l)