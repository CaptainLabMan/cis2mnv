from .utils import run_command
import gzip
from pathlib import Path
import shutil
import pysam
import pandas as pd
import pyranges1 as pr

def keep_only_main_gtf_transcripts(gtf_input: str | pr.PyRanges) -> pr.PyRanges:
    # ==============================================================================================================
    # Оставляем только 1 транскрипт на каждый ген (gene_id).
    # Исключением являются гены для которых есть MANE_Plus_Clinical, у них может быть два транскрипта.
    # Возвращает pr содержащий строки только с транскриптами.
    # ==============================================================================================================

    # --------------------------------------------------------------------------------------------------------------
    # Подгружаем pr содержащий только транскрипты.
    # (Можно загрузить весь и фильтрануть: Feature == "transcript")
    # --------------------------------------------------------------------------------------------------------------
    if isinstance(gtf_input, str):
        gtf_pr_transcripts = pr.read_gtf(gtf_input, duplicate_attr=True)
    elif isinstance(gtf_input, pr.PyRanges):
        gtf_pr_transcripts = gtf_input
    else:
        raise TypeError('gtf_input must be a file path string or a PyRanges object')
    
    gtf_pr_transcripts = gtf_pr_transcripts[gtf_pr_transcripts['Feature'] == 'transcript'].copy()

    # --------------------------------------------------------------------------------------------------------------
    # Превращение тэгов в список и разбиение на разные строки (взрыв/explode).
    # --------------------------------------------------------------------------------------------------------------
    gtf_pr_transcripts['tag'] = gtf_pr_transcripts['tag'].str.split(',')
    gtf_pr_transcripts_exploded = gtf_pr_transcripts.explode('tag')

    # --------------------------------------------------------------------------------------------------------------
    # Задаем и присваиваем приоритет каждому транскрипту по тэгу и биотипу транскриптов для дальнейшей сортировки с их участием
    # --------------------------------------------------------------------------------------------------------------
    tag_priority = {
        'MANE_Select': 0,
        'MANE Select': 0,
        'Ensembl_canonical': 1,
        'RefSeq Select': 1,
        'gencode_primary': 2,
        'gencode_basic': 3,
        'CCDS': 4,
    }

    transcript_biotype_priority = {
        'protein_coding': 0,
    }

    gtf_pr_transcripts_exploded['tag_priority'] = gtf_pr_transcripts_exploded['tag'].map(tag_priority).astype('Int64')
    gtf_pr_transcripts_exploded['transcript_biotype_priority'] = gtf_pr_transcripts_exploded['transcript_biotype'].map(transcript_biotype_priority).astype('Int64')

    # --------------------------------------------------------------------------------------------------------------
    # Сортируем
    # --------------------------------------------------------------------------------------------------------------
    sorting_columns = ['gene_id', 'tag_priority', 'transcript_support_level', 'transcript_biotype_priority']
    sorting_columns = [column for column in sorting_columns if column in gtf_pr_transcripts_exploded.columns] # На случай если в каком-то GTF есть не все столбцы (например в RefSeq нет столбца (тэга) transcript_support_level)
    gtf_pr_transcripts_exploded = gtf_pr_transcripts_exploded.sort_values(sorting_columns, na_position='last')

    # --------------------------------------------------------------------------------------------------------------
    # Оставляем только первый транскрипт для каждого гена (gene_id)
    # --------------------------------------------------------------------------------------------------------------
    gtf_pr_transcripts_singe_transcript = gtf_pr_transcripts_exploded.drop_duplicates(subset=['gene_id'], keep='first')

    # --------------------------------------------------------------------------------------------------------------
    # Собираем MANE_Plus_Clinical транскрипты
    # --------------------------------------------------------------------------------------------------------------
    gtf_pr_transcripts_mane_plus_clinical = gtf_pr_transcripts_exploded.query('tag == "MANE_Plus_Clinical"')

    # --------------------------------------------------------------------------------------------------------------
    # Объединяем датафреймы с основными транскриптами и транскриптами MANE_Plus_Clinical.
    # Убираем дубликаты на тот случай если MANE_Plus_Clinical уже является основным.
    # --------------------------------------------------------------------------------------------------------------
    gtf_pr_main_transcripts = pd.concat([gtf_pr_transcripts_singe_transcript, gtf_pr_transcripts_mane_plus_clinical], ignore_index=True)
    gtf_pr_main_transcripts = gtf_pr_main_transcripts.drop_duplicates(subset=['gene_id', 'transcript_id'])
    gtf_pr_main_transcripts = gtf_pr_main_transcripts.drop(['tag_priority', 'transcript_biotype_priority'], axis=1)

    return gtf_pr_main_transcripts


def sort_gtf(gtf_input_filepath, output_gtf_filepath):
    command = f'''gunzip -c "{gtf_input_filepath}" \
        | grep -v '^#' \
        | LC_ALL=C sort -t $'\t' -k1,1 -k4,4n -k5,5n \
        | bgzip -c > "{output_gtf_filepath}"'''
    run_command(command, pipefail=True)


def gz_to_bgz(input_filepath, output_filepath, rm_original=False):
    if Path(input_filepath).resolve() == Path(output_filepath).resolve():
        raise ValueError('Input and output paths must differ')

    with gzip.open(input_filepath, 'rb') as input_file:
        with pysam.BGZFile(str(output_filepath), 'w') as output_file:
            shutil.copyfileobj(input_file, output_file)

    if rm_original:
        Path(input_filepath).unlink()


def index_gtf(gtf_input_filepath):
    command = f'tabix -p gff {gtf_input_filepath}'
    run_command(command)


def calculate_cds_pos(gtf_table: pr.PyRanges) -> pr.PyRanges:
    '''Calculates CDS (+ stop_codon) positions by chromosome positions.
    Applicable only for CDS and stop_codon features. GTF should be filetered before usage.'''
    strand_map = {'+': 1, '-': -1}

    result = (
        gtf_table.copy()
        .assign(
            length=lambda df: df['End'] - df['Start'],
            weighed_start=lambda df: (
                df['Start'] * df['Strand'].map(strand_map).astype('int64')
            ),
        )
        .sort_values(['transcript_id', 'weighed_start', 'End'])
        .assign(
            cds_end=lambda df: df.groupby('transcript_id')['length'].cumsum(),
            cds_start=lambda df: df['cds_end'] - df['length'] + 1,
        )
    )

    return pr.PyRanges(result)