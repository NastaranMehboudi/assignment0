import sys
from collections import OrderedDict

"""
Assignment 0 Template for Structural Bioinformatics Assignments
"""

def protein_counter(fasta_file: str) -> int:
    count = 0
    with open(fasta_file, "r") as fh:
        for line in fh:
            if line.startswith(">"):
                count += 1
    return count

def kmer_counter(fasta_file: str, kmer_size: int = 2) -> dict:
    counts = OrderedDict()

    def add_sequence(seq: str):
        if not seq:
            return
        L = len(seq)
        if L < kmer_size:
            return
        for i in range(L - kmer_size + 1):
            kmer = seq[i:i + kmer_size]
            if kmer not in counts:
                counts[kmer] = 0
            counts[kmer] += 1

    with open(fasta_file, "r") as fh:
        cur = []
        for line in fh:
            if line.startswith(">"):
                if cur:
                    add_sequence("".join(cur).strip())
                    cur = []
            else:
                cur.append(line.strip())
        if cur:
            add_sequence("".join(cur).strip())

    sorted_keys = sorted(counts.keys(), key=lambda k: counts[k], reverse=True)
    return OrderedDict((k, counts[k]) for k in sorted_keys)

def print_function(fasta_files, output_file):
    with open(output_file, "w") as ofile:
        for fasta_file in fasta_files:
            ofile.write(fasta_file.strip().split("/")[-1] + "\n")
            ofile.write("Number of proteins: " + str(protein_counter(fasta_file)) + "\n")
            ofile.write("Kmer counts: " + str(kmer_counter(fasta_file)) + "\n\n")

def main(f1, f2, f3, out):
    fasta_files = [f1, f2, f3]
    print_function(fasta_files, out)

if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4])
