import sys
from collections import OrderedDict

"""
Assignment 0 Template for Structural Bioinformatics Assignments
"""


def protein_counter(fasta_file):
    """
    Count the number of proteins in a FASTA file.
    A new protein sequence starts at a line beginning with '>'.

    Parameters
    ----------
    fasta_file : str
        Path to FASTA file.

    Returns
    -------
    int
        Number of proteins in the file.
    """
    count = 0
    with open(fasta_file, "r") as fh:
        for line in fh:
            if line.startswith(">"):
                count += 1
    return count


def kmer_counter(fasta_file, kmer_size=2):
    """
    Count k-mers across all sequences in a FASTA file.

    Parameters
    ----------
    fasta_file : str
        Path to FASTA file.
    kmer_size : int
        Size of the k-mer (default = 2).

    Returns
    -------
    dict
        Dictionary of k-mer counts sorted in descending order by count.
    """
    counts = OrderedDict()

    def add_sequence(seq):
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
        seq = []
        for line in fh:
            if line.startswith(">"):
                # count the previous sequence
                if seq:
                    add_sequence("".join(seq).strip())
                    seq = []
            else:
                seq.append(line.strip())
        # last sequence
        if seq:
            add_sequence("".join(seq).strip())

    # sort by count descending (stable sort keeps first-seen order for ties)
    sorted_keys = sorted(counts.keys(), key=lambda k: counts[k], reverse=True)
    return OrderedDict((k, counts[k]) for k in sorted_keys)


def print_function(fasta_files, output_file):
    """
    Writes for each fasta file:
    - the file name
    - number of proteins
    - k-mer counts

    into the output file.
    """
    with open(output_file, "w") as ofile:
        for fasta_file in fasta_files:
            ofile.write(fasta_file.strip().split("/")[-1] + "\n")
            ofile.write("Number of proteins: " + str(protein_counter(fasta_file)) + "\n")
            ofile.write("Kmer counts: " + str(kmer_counter(fasta_file)) + "\n\n")

def print_function(fasta_files, output_file):
    """
    Writes the filename, number of proteins and kmer counts for each fasta file to the output file.
    """
    with open(output_file, "w") as ofile:
        for fasta_file in fasta_files:
            ofile.write(fasta_file.strip().split("/")[-1] + "\n")
            ofile.write("Number of proteins: " + str(protein_counter(fasta_file)) + "\n")
            ofile.write("Kmer counts: " + str(kmer_counter(fasta_file)) + "\n\n")

def main(fasta_file1, fasta_file2, fasta_file3, output_file):
    """
    Get fasta file paths and output file path as arguments and print the results.

    Parameters
    ----------
    fasta_file1 : str
    fasta_file2 : str
    fasta_file3 : str
    output_file : str
    """
    fasta_files = [fasta_file1, fasta_file2, fasta_file3]
    print_function(fasta_files, output_file)


if __name__ == "__main__":
    # Example:
    # python assignment0_template.py file1.fasta file2.fasta file3.fasta output.txt
    main(sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4])

