#! /usr/bin/env python

import csv
import argparse

def load_blast_ids(csv_file):
    idents = set()
    with open(csv_file, newline='') as fp:
        reader = csv.reader(fp)
        next(reader, None)
        for row in reader:
            if len(row) >= 2:
                raw_id = row[1].strip()
                
                try:
                    parts = raw_id.split('_', 2)
                    genome_id = f"{parts[0]}_{parts[1]}"
                    protein_id = parts[2]
                    # Add to set (which acts like dictionary keys for instant lookups)
                    idents.add((genome_id, protein_id))
                except IndexError:
                    idents.add((raw_id, raw_id))
                    
    return idents


def load_cds_ids(header_line):
    for h in header_line.split():
        return h.strip('>')


def extract_sequences(fasta_file, idents, output):
    with open(fasta_file) as fasta_in, open(output, 'w') as fasta_out:
        write = False
        header = ""
        sequence = []

        for line in fasta_in:
            if line.startswith(">"):
                if write and header and sequence:
                    fasta_out.write(header)
                    fasta_out.writelines(sequence)

                header = line
                #cds_id = load_cds_ids(header)

                #write = cds_id in idents
                #write = any(ident in header for ident in idents)
                #write = any((genome_id in header and protein_id in header) for genome_id, protein_id in idents)
                #write = any((protein_id in header) for genome_id, protein_id in idents)
                write = False # Default to False for the new sequence
                
                # 1. Extract the genome ID from the FASTA header
                # Strips the '>' and splits at '_lcl|' or similar boundaries
                try:
                    first_word = line.split()[0] # Gets ">GCF_039413375.1_lcl|..."
                    parts = first_word[1:].split('_', 2) # Chops off '>' and splits
                    genome_id = f"{parts[0]}_{parts[1]}" # Rebuilds "GCF_039413375.1"
                    
                    # 2. Extract the protein ID using the explicit tag
                    if '[protein_id=' in line:
                        protein_id = line.split('[protein_id=')[1].split(']')[0]
                        
                        # 3. The Dictionary/Set Lookup: Instant O(1) speed
                        if (genome_id, protein_id) in idents:
                            write = True
                except IndexError:
                    pass # Safely ignore headers that don't fit the expected formatting
                
                sequence = []
            else:
                if write:
                    sequence.append(line)

        if write and header and sequence:
            fasta_out.write(header)
            fasta_out.writelines(sequence)

if __name__ == "__main__":
    p = argparse.ArgumentParser()

    p.add_argument('blast_csv', help='The blast output in csv format (outfmt 10)')
    p.add_argument('cds_fasta', help='The concatinated Coding Sequence Fasta file from NCBI')
    p.add_argument('output', help='The output')

    args = p.parse_args()

    idents = load_blast_ids(args.blast_csv)
    extract_sequences(args.cds_fasta, idents, args.output)

