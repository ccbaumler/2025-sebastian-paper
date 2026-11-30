import pandas as pd
import csv
import itertools

configfile: "./config.yaml"

NCBI_KEY = os.environ.get("NCBI_API_KEY")

def sniff_delimiter(file_path, sample_size=2048):
    with open(file_path, 'r') as fp:
        sample = fp.read(sample_size)
        return csv.Sniffer().sniff(sample).delimiter

SAMPLES = []
SYMBOLS = []
PROTEINS = []

max_rows = 5 if config.get("test") else None
sample_delim = sniff_delimiter(config['sample_metadata'])

with open(config['sample_metadata'], mode='r', newline='') as fp:
    reader = csv.DictReader(fp, delimiter=sample_delim)
    for row in itertools.islice(reader, max_rows):
        SAMPLES.append(row['run'])

with open(config['protein_metadata'], mode='r', newline='') as fp:
    for line in itertools.islice(fp, max_rows):
        clean_name = line.strip()
        clean_name = clean_name.replace(" ","_")
        if clean_name:
            PROTEINS.append(clean_name)
print(PROTEINS)

OUTDIR = [ config.get('output_directory') if config.get('output_directory') is not None else './workflow-results' ]

dbdir = config.get('database_directory')

# Dictionary for correct slurm batch allocations
HICPUS_JOBS = {1: ['low', 1], 2: ['low', 1], 3: ['low', 25], 4: ['high', 25], 5: ['high', 50]}
BIGMEM_JOBS = {1: ['bml', 1], 2: ['bml', 1], 3: ['bml', 25], 4: ['bmh', 25], 5: ['bmh', 50]}

wildcard_constraints:
    sample = "(SRR|ERR|DRR)\d+",


rule all:
    input:
        #expand('{o}/cds_info/cds_idents.txt', o=OUTDIR),
        #expand('{o}/cds_info/cds_idents_data.zip', o=OUTDIR),
        #expand("{o}/cds_output/combined_cds.fna", o=OUTDIR),
        #expand("{o}/cds_output/combined_prot.faa", o=OUTDIR),
        #expand("{o}/blast_dbs/cds_db.pdb", o=OUTDIR),
        expand("{o}/blast_results/blastp_{prot}_output.csv", o=OUTDIR, prot=PROTEINS),
        #expand("{o}/cds_output/filtered_cds.fna", o=OUTDIR),
        #expand("{o}/mapped_reads/stats/{sample}_mapping_stats.tsv", o=OUTDIR, sample=SAMPLES),
        #expand("{o}/mapped_reads/stats/{sample}_coverage_stats.tsv", o=OUTDIR, sample=SAMPLES),
        #expand("{o}/mapped_reads/stats/{sample}_average_coverage_stats.tsv", o=OUTDIR, sample=SAMPLES),
        expand("{o}/protein_seqs/{prot}.faa.gz", o=OUTDIR, prot=PROTEINS),
        #expand("{o}/results/filtered_{sample}_merged_stats.csv", o=OUTDIR, sample=SAMPLES),
        expand("{o}/final_results_{prot}.csv", o=OUTDIR, prot=PROTEINS),

rule prep_genes:
    input:
        expand("{o}/protein_seqs/{prot}_split_files", o=OUTDIR, prot=PROTEINS),

def build_ncbi_query(wildcards, input):
    with open(input[0], "r") as f:
        proteins = [line.strip() for line in f if line.strip()]
    
    or_terms = [f'"{p}"[Protein Name]' for p in proteins]
    combined_queries = " OR ".join(or_terms)
    
    return f"({combined_queries}) AND (Bacteria[Organism]) AND (3[Protein Count] : 1000000[Protein Count])"


rule get_genes:
    input:
        csv = config['protein_metadata'],
    output:
        pgenes = "{o}/protein_seqs/{prot}.faa.gz",
    conda: 'envs/ncbi.yaml'
    resources:
        time = lambda wildcards, attempt: 18 * 60 * attempt,
        runtime = lambda wildcards, attempt: 18 * 60 * attempt,
    params:
        apikey=NCBI_KEY,
        query_string = build_ncbi_query
    shell:
        """
        echo "Sending batched query to NCBI..."
        
        # ipg: identical protein group or prot: protein
        # ipg are identical sequences found in the prot db
        esearch -db ipg -query '{wildcards.prot}[Protein Name] AND (Bacteria[Organism]) AND (3[Protein Count] : 1000000[Protein Count])' | efetch -format fasta | gzip -c > {output}
        """

checkpoint split_seqs:
    input:
        pgenes = "{o}/protein_seqs/{prot}.faa.gz",
        script = "scripts/split-fasta.py",
    output:
        split_dir = temporary(directory("{o}/protein_seqs/{prot}_split_files")),
    shell:
        """
        python {input.script} {input.pgenes} -o {wildcards.o} -n 1000
        """

# This should be updated to use DIAMOND!
rule blastp:
  input:
    genes = "{o}/protein_seqs/{prot}_split_files/{prot}_{chunk}.fasta",
    db = "{o}/blast_dbs/cds_db.pdb"
  output:
     temp = temporary("{o}/blast_results/chunks/blast_{prot}_{chunk}_processed.csv"),
  params:
     db = "{o}/blast_dbs/cds_db"
  resources:
    mem_mb = lambda wildcards, attempt: 24 * 1024 * attempt,
    disk_mb = lambda wildcards, attempt: 24 * 1024 * attempt,
    time = lambda wildcards, attempt: 18 * 60 * attempt,
    runtime = lambda wildcards, attempt: 18 * 60 * attempt,
    allowed_jobs = lambda wildcards, attempt: HICPUS_JOBS[attempt][1],
    partition= lambda wildcards, attempt: HICPUS_JOBS[attempt][0],
  threads: 32
  conda: "envs/sebastian_env.yml"
  shell:
    """
    blastp \
      -query {input.genes} \
      -db {params.db} \
      -evalue 1e-20 \
      -outfmt "10 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qcovs" \
      -out {output.temp} \
      -num_threads {threads}

    """

def aggregate_chunks(wildcards):
    # Wait for the checkpoint to complete and get its output directory
    checkpoint_output = checkpoints.split_seqs.get(
        o=wildcards.o,
        prot=wildcards.prot
    ).output.split_dir

    # Identify all the generated {chunk} numbers
    file_pattern = os.path.join(checkpoint_output, "{prot}_{chunk}.fasta")
    
    # 1. DIAGNOSTIC PRINT: See exactly what path Snakemake is searching
    print(f"\n--- DEBUG: Searching for chunks using pattern: {file_pattern} ---")
    
    chunks = glob_wildcards(file_pattern).chunk
    
    # 2. DIAGNOSTIC PRINT: See what it actually found
    print(f"--- DEBUG: Found chunks: {chunks} ---\n")

    # 3. FAILSAFE: Stop the pipeline if the list is empty
    if not chunks:
        raise ValueError(f"ERROR: No chunks found in {checkpoint_output}! Check if the files actually exist and match the naming pattern.")

    return expand(
        "{o}/blast_results/chunks/blast_{prot}_{chunk}_processed.csv",
        prot=wildcards.prot,
        o=wildcards.o,
        chunk=chunks
    )

rule gather_blastp:
    input:
        temp = aggregate_chunks
    output:
        csv = "{o}/blast_results/blastp_{prot}_output.csv",
    shell:
        """
        cat <(printf "qseqid,sseqid,pident,length,mismatch,gapopen,qstart,qend,sstart,send,e_value,bit_score,qcovs\\n") \
            {input.temp} > {output.csv}
        """

rule make_contig_list: 
  input:
    blast_hits = "{o}/blast_results/blastp_{prot}_output.csv",
    cds = "{o}/cds_output/combined_cds.fna",
    script = "scripts/extract_cds_contigs.py",
  output:
    contigs = "{o}/cds_output/filtered_cds_{prot}.fna",
  priority: 1
  resources:
    mem_mb = lambda wildcards, attempt: 4 * 1024 * attempt,
    disk_mb = lambda wildcards, attempt: 4 * 1024 * attempt,
    time = lambda wildcards, attempt: 3 * 60 * attempt,
    runtime = lambda wildcards, attempt: 3 * 60 * attempt,
    allowed_jobs = lambda wildcards, attempt: BIGMEM_JOBS[attempt][1],
    partition= lambda wildcards, attempt: BIGMEM_JOBS[attempt][0],
  conda: "envs/sebastian_env.yml"
  shell:
    """
    {input.script} {input.blast_hits} {input.cds} {output.contigs}
    """

rule minimap2:
  input:
    contigs = "{o}/cds_output/filtered_cds_{prot}.fna",
    fq1 = "{o}/fastp_output/trim/{sample}_1_trim.fastq.gz", #"{o}/fastq/{sample}_1.fastq.gz",
    fq2 = "{o}/fastp_output/trim/{sample}_2_trim.fastq.gz", #"{o}/fastq/{sample}_2.fastq.gz",
  output:
    sorted_bam = temporary("{o}/mapped_reads/{sample}.x.{prot}.sorted.bam"),
  threads: 16
  resources:
    mem_mb = lambda wildcards, attempt: 24 * 1024 * attempt,
    disk_mb = lambda wildcards, attempt: 24 * 1024 * attempt,
    time = lambda wildcards, attempt: 18 * 60 * attempt,
    runtime = lambda wildcards, attempt: 18 * 60 * attempt,
    allowed_jobs = lambda wildcards, attempt: HICPUS_JOBS[attempt][1],
    partition= lambda wildcards, attempt: HICPUS_JOBS[attempt][0],
  conda: "envs/sebastian_env.yml"
  shell:"""
    minimap2 -ax sr -t {threads} \
      {input.contigs} \
      {input.fq1} {input.fq2} \
    | samtools sort -@ {threads} -o {output.sorted_bam}
    """
   
rule index_bam:
  input:
    sorted_bam = "{o}/mapped_reads/{sample}.x.{prot}.sorted.bam"
  output:
    sorted_bai = temporary("{o}/mapped_reads/{sample}.x.{prot}.sorted.bam.bai"),
  conda: "envs/sebastian_env.yml"
  resources:
    mem_mb = lambda wildcards, attempt: 16 * 1024 * attempt,
    disk_mb = lambda wildcards, attempt: 16 * 1024 * attempt,
    time = lambda wildcards, attempt: 4 * 60 * attempt,
    runtime = lambda wildcards, attempt: 4 * 60 * attempt,
    allowed_jobs = lambda wildcards, attempt: BIGMEM_JOBS[attempt][1],
    partition= lambda wildcards, attempt: HICPUS_JOBS[attempt][0],
  shell:
    """
    samtools index {input.sorted_bam}
    """

rule reads_mapped:
  input:
    sorted_bai = "{o}/mapped_reads/{sample}.x.{prot}.sorted.bam.bai",
    sorted_bam = "{o}/mapped_reads/{sample}.x.{prot}.sorted.bam",
    script = "scripts/aggregating_depth.py",
  output:
    map = "{o}/mapped_reads/stats/{sample}.x.{prot}_mapping_stats.tsv",
    coverage = "{o}/mapped_reads/stats/{sample}.x.{prot}_coverage_stats.tsv",
    ave_cov = "{o}/mapped_reads/stats/{sample}.x.{prot}_average_coverage_stats.tsv",
  resources:
    mem_mb = lambda wildcards, attempt: 12 * 1024 * attempt,
    disk_mb = lambda wildcards, attempt: 14 * 1024 * attempt,
    time = lambda wildcards, attempt: 4 * 60 * attempt,
    runtime = lambda wildcards, attempt: 4 * 60 * attempt,
    allowed_jobs = lambda wildcards, attempt: BIGMEM_JOBS[attempt][1],
    partition= lambda wildcards, attempt: HICPUS_JOBS[attempt][0],
  conda: "envs/sebastian_env.yml"
  priority: 1
  shell:
    """
    (echo -e "contig\tlength\tmapped\tunmapped\tnet_mapped"; \
    samtools idxstats {input.sorted_bam} | \
    awk -F'\t' '{{print $0 "\t" ($3 - $4)}}') > {output.map}

    samtools depth -aa {input.sorted_bam} > {output.coverage}

    {input.script} {output.coverage} {output.ave_cov}
    """

rule merge_stats: 
  input:
    map = "{o}/mapped_reads/stats/{sample}.x.{prot}_mapping_stats.tsv",
    ave_cov = "{o}/mapped_reads/stats/{sample}.x.{prot}_average_coverage_stats.tsv",
    script = "scripts/merge_stats_3.py",
  output:
    merged = "{o}/results/filtered_{sample}.x.{prot}_merged_stats.csv",
  params:
    contig_list_csv = "{o}/contiglist.csv",
    fna_dir = "{o}/prodigal_output/", 
    fna_ext = "fna"
  resources:
    mem_mb = lambda wildcards, attempt: 4 * 1024 * attempt,
    disk_mb = lambda wildcards, attempt: 4 * 1024 * attempt,
    time = lambda wildcards, attempt: 1 * 60 * attempt,
    runtime = lambda wildcards, attempt: 1 * 60 * attempt,
    allowed_jobs = lambda wildcards, attempt: BIGMEM_JOBS[attempt][1],
    partition= lambda wildcards, attempt: BIGMEM_JOBS[attempt][0],
  conda: "envs/sebastian_env.yml"
  shell:
    """
    {input.script} \
      {wildcards.sample} \
      {wildcards.prot} \
      -d $(dirname {input.map}) \
      -o {output.merged} \
      --filter
    """

rule merge_stats_wholistic: 
  input:
    meta = config['sample_metadata'],
    merged = expand("{o}/results/filtered_{sample}.x.{prot}_merged_stats.csv", o=OUTDIR, sample = SAMPLES, prot = PROTEINS),
    script = "scripts/merge_stats_4.py",
  output:
    "{o}/final_results_{prot}.csv",
  resources:
    mem_mb = lambda wildcards, attempt: 4 * 1024 * attempt,
    disk_mb = lambda wildcards, attempt: 4 * 1024 * attempt,
    time = lambda wildcards, attempt: 1 * 60 * attempt,
    runtime = lambda wildcards, attempt: 1 * 60 * attempt,
    allowed_jobs = lambda wildcards, attempt: BIGMEM_JOBS[attempt][1],
    partition= lambda wildcards, attempt: BIGMEM_JOBS[attempt][0],
  conda: "envs/sebastian_env.yml"
  shell:
    """
    {input.script} \
      -m {input.meta} \
      -t {wildcards.prot} \
      -i $(dirname {input.merged[0]}) \
      -o {output} 
    """
