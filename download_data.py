from pathlib import Path
from utils import fetch_file, fetch_gz_file_as_bgz

# ==============================================================================================================
# Settings
# ==============================================================================================================
main_path = Path.cwd()
refs_dir = main_path / 'data/refs'
mappings_dir = main_path / 'data/refs/mappings'
dbs_dir = main_path / 'data/dbs'

source = 'refseq' # ensembl / refseq
ensembl_version = 116

# ==============================================================================================================
# Download files
# ==============================================================================================================
refs_urls = {
    'ensembl': {
        'ensembl.fa.gz': f'https://ftp.ensembl.org/pub/release-{ensembl_version}/fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna.toplevel.fa.gz',
        'ensembl.gtf.gz': f'https://ftp.ensembl.org/pub/release-{ensembl_version}/gtf/homo_sapiens/Homo_sapiens.GRCh38.{ensembl_version}.chr.gtf.gz',
        'ensembl_protein.fa.gz': f'https://ftp.ensembl.org/pub/release-{ensembl_version}/fasta/homo_sapiens/pep/Homo_sapiens.GRCh38.pep.all.fa.gz'
    },
    'refseq': {
        'refseq.fa.gz': 'https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/405/GCF_000001405.40_GRCh38.p14/GCF_000001405.40_GRCh38.p14_genomic.fna.gz',
        'refseq.gtf.gz': 'https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/405/GCF_000001405.40_GRCh38.p14/GCF_000001405.40_GRCh38.p14_genomic.gtf.gz',
        'refseq_protein.fa.gz': 'https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/405/GCF_000001405.40_GRCh38.p14/GCF_000001405.40_GRCh38.p14_protein.faa.gz',
    }
}

mappings_urls = {
    'chr_mappings.txt': 'https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/405/GCF_000001405.40_GRCh38.p14/GCF_000001405.40_GRCh38.p14_assembly_report.txt',
    'ensembl_to_refseq_mappings.tsv.gz': f'https://ftp.ensembl.org/pub/release-{ensembl_version}/tsv/homo_sapiens/Homo_sapiens.GRCh38.{ensembl_version}.refseq.tsv.gz',
    'ensembl_to_uniprot_mappings.tsv.gz': f'https://ftp.ensembl.org/pub/release-{ensembl_version}/tsv/homo_sapiens/Homo_sapiens.GRCh38.{ensembl_version}.uniprot.tsv.gz',
}

dbs_urls = {
    'clinvar.txt.gz': 'https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz',
    'alpha_missense.tsv.gz': 'https://storage.googleapis.com/dm_alphamissense/AlphaMissense_aa_substitutions.tsv.gz',
    'alpha_missense_isoforms.tsv.gz': 'https://storage.googleapis.com/dm_alphamissense/AlphaMissense_isoforms_aa_substitutions.tsv.gz'
}

for filename, url in refs_urls[source].items():
    if filename.endswith(('.fa.gz', '.fasta.gz', '.faa.gz', '.fna.gz')):
        fetch_gz_file_as_bgz(url, output_dir = refs_dir / source, filename = filename)
    else:
        fetch_file(url, output_dir = refs_dir / source, filename = filename)

for filename, url in mappings_urls.items():
    fetch_file(url, output_dir = mappings_dir, filename = filename)

for filename, url in dbs_urls.items():
    fetch_file(url, output_dir = dbs_dir, filename = filename)