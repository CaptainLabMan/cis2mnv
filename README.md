# cis2mnv

**cis2mnv** - инструмент для выявления и аннотации **MNV** (multi nucleotide variants) на основе VCF вариантов.  

## Быстрая установка
### Клонирование репозитория
```bash
git clone https://github.com/CaptainLabMan/cis2mnv.git
cd cis2mnv
```

### Создание виртуальных сред [mamba](https://github.com/conda-forge/miniforge)
#### Виртуальная среда cis2mnv
```bash
mamba env create -f environment.yaml
```

##### Установка форка PyRanges1
В данный момент для корректной работы требуется установка [форка PyRanges1](https://github.com/CaptainLabMan/pyranges1.git):
```bash
git clone -b fix/gtf-tag-export https://github.com/CaptainLabMan/pyranges1.git
mamba run -n cis2mnv.venv python -m pip install -e ./pyranges1
```

Проверка корректности установки:
```bash
mamba run -n cis2mnv.venv python -m pip show pyranges1
```
В случае успеха в поле `Editable project location` должен выводиться путь к локальному форку.

Установка официальной версии вместо форка:
```bash
mamba run -n cis2mnv.venv python -m pip uninstall -y pyranges1
mamba run -n cis2mnv.venv python -m pip install pyranges1
```

#### Виртуальная среда [VEP](https://github.com/ensembl/ensembl-vep)
Linux:  
```bash
mamba env create -f environment.vep.yaml
```
MacOS:
```bash
CONDA_SUBDIR=osx-64 mamba env create -f environment.vep.yaml
```

#### Виртуальная среда [SnpEff](https://pcingola.github.io/SnpEff/snpeff/introduction/) 
```bash
mamba env create -f environment.snpeff.yaml
```

### Быстрая загрузка и подготовка всех необходимых референсов и баз данных.
```bash
mamba run -n cis2mnv.venv ./setup --source [source]
```

**Доступные источники `--source/-s`:**  
 - ensembl
 - refseq

Команда `setup` автоматически загружает и подготавливает все необходимые файлы для быстрого запуска **cis2mnv**.  
Все файлы сохраняются в директорию data (создается при выполнении).  

В результате выполнения команды будут загружены:  
 - **Рефересы** (в зависимости от выбранного источника: ensembl/refseq):
   - reference.fna.gz (нуклеотидная последовательность)
   - eference.faa.gz (аминокислотная последовательность)
   - reference.gtf.gz (структура генов и транскриптов)
 - **Мэппинги:**
   - Названия хромосом между различными источниками (ucsc <-> refseq <-> genbank <-> ensembl)
   - Идентификаторов транскриптов между ensembl и refseq
   - Идентификаторов транскриптов между ensembl и uniprot
 - **Базы данных:**
   - ClinVar [variant_summary](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/)
   - [AlphaMissense](https://console.cloud.google.com/storage/browser/dm_alphamissense;tab=objects?prefix=&forceOnObjectsSortingFiltering=false):
     - AlphaMissense_aa_substitutions (основные изоформа с uniprot идентификаторами)
     - AlphaMissense_isoforms_aa_substitutions (дополнительные изоформы с ensembl идентификаторами)

## Быстрый запуск
### Выяление MNV на основе VCF вариантов
```bash
mamba run -n cis2mnv.venv \
    ./cis2mnv call \
        --input_vcf input.vcf \
        --fasta reference.fna.gz \
        --bam reads.bam \
        --bed regions.bed \
        --only_pass_variants \
        --cds_table cds_table.parquet \
        --remove_intermediate_files \
        --compress \
        --output_vcf output.vcf.gz
```

### Функциональная аннотация выявленных MNV при помощи VEP/SnpEff (пример)
#### VEP
```bash
mamba run -n cis2mnv-vep.venv \
    vep \
        --input_file input.vcf \
        --gtf reference.gtf.gz \
        --fasta reference.fna.gz \
        --warning_file STDERR \
        --no_stats \
        --force_overwrite \
        --format vcf \
        --vcf \
        --compress_output bgzip \
        --symbol \
        --protein \
        --hgvs \
        --output_file output.vcf.gz
```

#### SnpEff
```bash
mamba run -n cis2mnv-snpeff.venv \
    snpeff ann \
        -canon \
        -noStats \
        -download hg38 input.vcf \
        | bgzip -c > output.vcf.gz'
```

### Аннотация при помощи баз данных аминокислотных замен (ClinVar, AlphaMissense)
```bash
mamba run -n cis2mnv.venv \
    ./cis2mnv annotate \
        --input_vcf input.vcf \
        --db_filepath data/dbs/aa_annotations_db.tsv.gz \
        --protein_fasta_filepath reference.faa.gz \
        --transcript_id_to_protein_id_mappings_filepath data/refs/mappings/transcript_id_to_protein_id_mappings_no_version.json \
        --data_types am_pathogenicity=Float64 \
        --aggregation_types hgvsp=first am_pathogenicity=max \
        --drop_version \
        --output_vcf output.vcf
```

## Подробное описание
В cis2mnv доступны следующие команды:
 - download_bundle
 - prepare_refs
 - prepare_dbs
 - merge_dbs
 - call
 - annotate