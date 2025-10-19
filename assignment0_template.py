def print_function(fasta_files, output_file):
    """
    Writes the filename, number of proteins and kmer counts for each fasta file to the output file.
    """
    with open(output_file, "w") as ofile:
        for fasta_file in fasta_files:
            ofile.write(fasta_file.strip().split("/")[-1] + "\n")
            ofile.write("Number of proteins: " + str(protein_counter(fasta_file)) + "\n")
            ofile.write("Kmer counts: " + str(kmer_counter(fasta_file)) + "\n\n")
