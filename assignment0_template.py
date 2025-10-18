import sys
from collections import OrderedDict

"""
Assignment 0 Template for Structural Bioinformatics Assignments
"""


def protein_counter(fasta_file: str) -> int:
    """
    Count protein sequences in a FASTA file.
    A protein sequence starts at a header line beginning with '>'.

    Parameters
    ----------
    fasta_file : str
        Path to the FASTA file.

    Returns
    -------
    int
        Number of protein sequences (number of headers).
    """
    count = 0
    with open(fasta_file, "r") as fh:
        for line in fh:
            if line.startswith(">"):
                count += 1
    return count


def kmer_counter(fasta_file: str, kmer_size: int = 2) -> dict:
    """
    Count k-mers across all sequences in a FASTA file.

    The dictionary is returned sorted in descending order of counts.
    For ties, the original first-seen order is preserved (stable sort),
    which matches the test’s expected ordering.

    Parameters
    ----------
    fasta_file : str
        Path to the FASTA file.
    kmer_size : int
        Size of k-mer (default: 2).

    Returns
    -------
    dict
        Descending-order dictionary: {kmer: count}
    """
    # keep insertion order for "first seen" tracking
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
                # finalize previous sequence
                if cur:
                    add_sequence("".join(cur).strip())
                    cur = []
            else:
                cur.append(line.strip())
        # last sequence (if file doesn't end with header)
        if cur:
            add_sequence("".join(cur).strip())

    # stable sort by count descending (ties keep first-seen order)
    sorted_keys = sorted(counts.keys(), key=lambda k: counts[k], reverse=True)
    return OrderedDict((k, counts[k]) for k in sorted_keys)


def print_function(fasta_files, output_file):
    """
    Write, for each fasta file, the filename, number of proteins,
    and the k-mer counts to the output file.
    """
    with open(output_file, "w") as ofile:
        for fasta_file in fasta_files:
            ofile.write(fasta_file.strip().split("/")[-1] + "\n")
            ofile.write("Number of proteins: " + str(protein_counter(fasta_file)) + "\n")
            ofile.write("Kmer counts: " + str(kmer_counter(fasta_file)) + "\n\n")


def main(fasta_file1, fasta_file2, fasta_file3, output_file):
    """
    Collect three FASTA paths and an output path and write results.
    """
    fasta_files = [fasta_file1, fasta_file2, fasta_file3]
    print_function(fasta_files, output_file)


if __name__ == "__main__":
    # Expecting: python assignment0_template.py <f1> <f2> <f3> <out>
    main(sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4])
