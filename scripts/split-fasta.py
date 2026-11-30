#! /usr/bin/env python
import argparse
import os
import gzip

def check_extension(choices):
    class Act(argparse.Action):
        def __call__(self, parser, namespace, fname, option_string=None):
            # Check if the file ends with any of the allowed extensions
            if not any(fname.endswith(f".{ext}") for ext in choices):
                parser.error(f"File doesn't end with one of {choices}")
            else:
                setattr(namespace, self.dest, fname)
    return Act

def main():
    my_parser = argparse.ArgumentParser(
        prog='splitfasta', 
        description='Splits a Fasta file into individual Fasta files or discrete chunks'
    )

    my_parser.add_argument('File',
                           help='Name of the fasta file (.faa, .fna, .fa, .fasta, .faa.gz, .fna.gz, .fa.gz, .fasta.gz)',
                           action=check_extension({'fasta', 'faa', 'fna', 'fa', 'fasta.gz', 'fa.gz', 'faa.gz', 'fna.gz'}))
    my_parser.add_argument("-o", "--outdir",
                          help='Parent file path to the directory containing the split sequence files',
                          type=str)
                           
    my_parser.add_argument('-n', '--num-seqs',
                           help='Number of sequences per split file (default: 1)',
                           type=int,
                           default=1)

    args = my_parser.parse_args()
    input_file = args.File
    chunk_size = args.num_seqs

    if input_file.endswith('.gz'):
        only_file_name = os.path.splitext(os.path.splitext(input_file)[0])[0]
    else:
        only_file_name = os.path.splitext(input_file)[0] 

   # # Get just the filename, ignoring the directory path
   # file_name_only = os.path.basename(input_file)
   # 
   # # Extract base name cleanly
   # if file_name_only.endswith('.gz'):
   #     raw_base = os.path.splitext(os.path.splitext(file_name_only)[0])[0]
   # else:
   #     raw_base = os.path.splitext(file_name_only)[0]
   # 
   # # Split by underscore into a list of words
   # parts = raw_base.split('_')
   # 
   # # Drop the last two substrings and rejoin with underscores
   # # e.g., ['protein', 'seqs', 'dynamic1', 'dynamic2'] -> 'protein_seqs'
   # if len(parts) > 2:
   #     only_file_name = "_".join(parts[:-2])
   # else:
   #     only_file_name = raw_base # Fallback in case the filename has fewer than 2 underscores

    DEST_DIR = os.path.join(args.outdir, f"{only_file_name}_split_files")
    try:
        os.mkdir(DEST_DIR)
    except FileExistsError:
        pass

    # Determine the correct open function and mode based on compression
    open_func = gzip.open if input_file.endswith('.gz') else open
    mode = 'rt' if input_file.endswith('.gz') else 'r'

    with open_func(input_file, mode) as f:
        data = f.read().split('>')
        
        # data[0] is typically empty (the space before the first '>')
        sequences = data[1:]

        # Group and write sequences based on the chunk_size
        for chunk_idx in range(0, len(sequences), chunk_size):
            # Calculate the current file index (1, 2, 3...)
            file_number = (chunk_idx // chunk_size) + 1
            new_file_name = os.path.basename(f'{only_file_name}_{file_number}.fasta')
            print(DEST_DIR, os.path.join(DEST_DIR, new_file_name))
            with open(os.path.join(DEST_DIR, new_file_name), 'w') as out_f:
                # Write all sequences in the current chunk
                for seq in sequences[chunk_idx:chunk_idx + chunk_size]:
                    out_f.write('>' + seq)

if __name__ == '__main__':
    main()
