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

#### Виртуальная средаVEP
For Linux:  
```bash
mamba env create -f environment.vep.yaml
```
For MacOS:
```bash
CONDA_SUBDIR=osx-64 mamba env create -f environment.vep.yaml
```

#### Виртуальная среда VEP
For Linux:  
```bash
mamba env create -f environment.snpeff.yaml
```

### Загрузка и подготовка всех необходимых референсов и баз данных
```bash
mamba run -n cis2mnv.venv ./setup -s [source]
```

Available sources (--sources/-s):  
 - ensembl
 - refseq

## Быстрый запуск







