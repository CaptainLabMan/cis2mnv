# cis2mnv

**cis2mnv** - инструмент для выявления и аннотации **MNV** (multi nucleotide variants) на основе вариантов VCF файла.  

## Быстрая установка
### Клонирование репозитория
```bash
git clone https://github.com/CaptainLabMan/cis2mnv.git
cd cis2mnv
```

### Создание виртуальных сред mamba
#### Виртуальная среда cis2mnv
```bash
mamba env create -f environment.yaml
```

#### Виртуальная среда VEP
Linux:  
```bash
mamba env create -f environment.vep.yaml
```
MacOS:
```bash
CONDA_SUBDIR=osx-64 mamba env create -f environment.vep.yaml
```

#### Виртуальная среда SnpEff 
```bash
mamba env create -f environment.snpeff.yaml
```

### Загрузка и подготовка всех необходимых референсов и баз данных
```bash
mamba run -n cis2mnv.venv ./setup --source [source]
```

**Доступные источники (--sources/-s):**  
 - ensembl
 - refseq

## Быстрый запуск
```bash
mamba run -n cis2mnv.venv \
    ./cis2mnv call \
        --input_vcf input.vcf \
        --fasta reference.fasta \
        --bam reads.bam \
        --bed regions.bed \
        --merge_overlapped_regions 0 \
        --only_pass_variants 1 \
        --cds_table cds_table.parquet \
        --remove_intermediate_files 1 \
        --compress 1 \
        --output_vcf output.vcf
```





