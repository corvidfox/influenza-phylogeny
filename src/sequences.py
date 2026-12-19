# sequences.py
# RESPONSIBILITIES: Entrez retrieval, sequence validation, FASTA preparation, MUSCLE alignment
# Should NOT handle: Tree construction, plotting

def validate_accessions(accessions):
    # Validate accession input structure
    # Input: sequence of accession strings
    # Output: cleaned accession list

    # Placeholder
    return NULL

def fetch_sequences(accessions):
    # Retrieve NCBI records via ENTREZ API
    # Input: accessions, in ENTREZ configuration (?) -- or do this separately?
    # Output: list[SeqRecord]

    # Placeholder
    return NULL

def read_fasta(fasta_file_path):
    # Load previously downloaded sequences
    # Input: FASTA file path
    # Output: list[SeqRecord]

    # Placeholder
    return NULL

def write_fasta(SeqRecords, output_path):
    # Save sequences in FASTA format
    # Input: Sequence records, output path
    # Output: list[SeqRecord]

    # Placeholder
    return NULL

def validate_sequences(SeqRecord):
    # Check sequence suitability against assumptions
    # Input: list[SeqRecord]
    # Output: Validated list[SeqRecord]

    # Placeholder
    return NULL

def align_sequences(SeqRecord, muscle_config):
    # Perform MUSCLES alignment
    # Input: Sequence records, MUSCLE configuration
    # Output: MultipleSeqAlignment

    # Placeholder
    return NULL