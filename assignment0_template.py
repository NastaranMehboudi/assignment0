import sys
import math


"""
Assignment 0 Template for Structural Bioinformatics Assignments

Created by Alper Yurtseven on 27 Sep 2024
"""

def protein_counter(fasta_file):

    """
        Function to count proteins in given fasta file

        Parameters
        ----------
        fasta_file : str
            path of fasta file

        Return
        ----------
        protein_count : int
            integer value of number of proteins in the file

    """

    protein_count = 0
     
    #TODO 

    """
    Hint : You can use following steps;

        1. Open fasta file
        2. Read line by line
        3. Set a counter to zero to store number of proteins
        4. Iterate over lines and increase counter when new protein begins
        5. Return number

    """

    return protein_count

def kmer_counter(fasta_file, kmer_size=2):

    """
        Function to count kmers in given fasta file

        Parameters
        ----------
        fasta_file : str
            path of fasta file

        Return
        ----------
        sorted_kmer_counts : dictionary
            Descending order sorted dictionary of kmer counts
            key: str k-mer
            value: how many times it is observed

    """

    sorted_kmer_counts = {}

    # TODO

    return sorted_kmer_counts

from collections import Counter

def kmer_counter(fasta_file, kmer_size=2):
    counts = Counter()
    seq_buf = []

    with open(fasta_file, "r") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                # End of a sequence; count k-mers
                if seq_buf:
                    s = "".join(seq_buf)
                    for i in range(len(s) - kmer_size + 1):
                        counts[s[i:i+kmer_size]] += 1
                    seq_buf = []
            else:
                seq_buf.append(line)

        # Handle the last sequence (if the file does not end with '>')
        if seq_buf:
            s = "".join(seq_buf)
            for i in range(len(s) - kmer_size + 1):
                counts[s[i:i+kmer_size]] += 1

    # Return a regular dict sorted by counts in descending order (not OrderedDict)
    return {k: v for k, v in sorted(counts.items(), key=lambda x: x[1], reverse=True)}

def main(fasta_file1, fasta_file2, fasta_file3, output_file):

    """
        Function to get fasta file paths and output path as arguments and prints

        Parameters
        ----------
        fasta_file1 : str
            path of first fasta file
        
        fasta_file2 : str
            path of second fasta file
        
        fasta_file3 : str
            path of third fasta file

        output_file : str
            path of output file

        Return
        ----------
        None

    """

    fasta_files = [fasta_file1, fasta_file2, fasta_file3]

    print_function(fasta_files, output_file)

if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4])
