import re
import gzip
from pathlib import Path
import pysam
from Bio.SeqUtils import seq3
import pandas as pd
import duckdb


def extract_protein_position(value):
    '''N109S -> 109
    p.Asn109Ser -> 109
    p.Gly1046_Arg1048del -> 1046
    p.Val110delinsArgLeu -> 110'''

    match = re.search(r'\d+', value)
    if match is None:
        raise ValueError(f'Protein position not found in {value!r}')
    return int(match.group())


def create_transcripts_mapping(ensembl_refseq_filepath: str, ensembl_uniprot_filepath: str, mapping: list, output_format: str):
    '''mapping: 'ensembl' / 'refseq' / 'uniprot'. Example: ['ensembl', 'refseq']
    output_format: 'df' / 'dict'
    '''

    # ==============================================================================================================
    # Open files as DF
    # ==============================================================================================================
    ensembl_refseq_df = pd.read_csv(ensembl_refseq_filepath, sep='\t')
    ensembl_uniprot_df = pd.read_csv(ensembl_uniprot_filepath, sep='\t')

    # --------------------------------------------------------------------------------------------------------------
    # Convert source_identity and xref_identity columns values into numeric values
    # --------------------------------------------------------------------------------------------------------------
    for df in (ensembl_refseq_df, ensembl_uniprot_df):
        for column in ('source_identity', 'xref_identity'):
            df[column] = pd.to_numeric(
                df[column], errors='coerce',
            )

    # --------------------------------------------------------------------------------------------------------------
    # Filter DFs
    # --------------------------------------------------------------------------------------------------------------
    ensembl_refseq_df = (ensembl_refseq_df
                            .query('db_name == "RefSeq_mRNA" and info_type == "DIRECT" and source_identity == 100 and xref_identity == 100')
                            [['transcript_stable_id', 'xref']]
                            .rename(columns={'transcript_stable_id': 'ensembl', 'xref': 'refseq'}))
    #ensembl_refseq_df.to_parquet(mappings_dir / 'ensembl_refseq_mapping.parquet', index=False, compression='zstd')

    ensembl_uniprot_df = (ensembl_uniprot_df
                            .query('info_type == "DIRECT" and source_identity == 100 and xref_identity == 100')
                            [['transcript_stable_id', 'xref']]
                            .rename(columns={'transcript_stable_id': 'ensembl', 'xref': 'uniprot'}))
    #ensembl_uniprot_df.to_parquet(mappings_dir / 'ensembl_uniprot_mapping.parquet', index=False, compression='zstd')

    # --------------------------------------------------------------------------------------------------------------
    # Merge DFs
    # --------------------------------------------------------------------------------------------------------------
    mapping_df = (ensembl_refseq_df
                .merge(ensembl_uniprot_df, on='ensembl', how='outer'))
    #mapping_df.to_parquet(mappings_dir / 'ensembl_refseq_uniprot_mapping.parquet', index=False, compression='zstd')

    # --------------------------------------------------------------------------------------------------------------
    # Select target mappings columns and drop NA and duplicates
    # --------------------------------------------------------------------------------------------------------------
    target_mapping_df = (
        mapping_df[mapping]
        .dropna(subset=mapping)
        .drop_duplicates()
        .reset_index(drop=True)
    )

    # --------------------------------------------------------------------------------------------------------------
    # Prepare output
    # --------------------------------------------------------------------------------------------------------------
    if output_format == 'df':
        return target_mapping_df
    elif output_format == 'dict':
        return (target_mapping_df
                .groupby(mapping[0])[mapping[1]]
                .agg(list)
                .to_dict())
    else:
        raise ValueError('Wrong output format. Available formats: df / dict')


def prepare_clinvar(input_filpath, output_filepath, assembly='GRCh38', mapping_df=None):
    '''available assemblies: GRCh37 / GRCh38
    available transcripts: refseq / ensembl'''

    clinvar_df = pd.read_csv(input_filpath, sep='\t', usecols=['Name', 'ClinicalSignificance', 'Assembly'], dtype={'ClinicalSignificance': 'category', 'Assembly': 'category'})

    # ==============================================================================================================
    # Select assembly and clear data
    # ==============================================================================================================
    clinvar_df_filtered = (clinvar_df[clinvar_df['Assembly'] == assembly]
                            .replace('-', pd.NA)
                            .dropna(subset=['Name', 'ClinicalSignificance'], how='any'))

    # ==============================================================================================================
    # Parse HGVS Name
    # ==============================================================================================================
    clinvar_df_filtered[['HGVSc', 'HGVSp']] = clinvar_df_filtered['Name'].str.split(' ', n=1, expand=True).reindex(columns=[0, 1])
    clinvar_df_filtered[['transcript', 'HGVSc']] = clinvar_df_filtered['HGVSc'].str.split(':', n=1, expand=True).reindex(columns=[0, 1])
    clinvar_df_filtered[['transcript', 'gene_name']] = clinvar_df_filtered['transcript'].str.split('(', n=1, expand=True).reindex(columns=[0, 1])
    clinvar_df_filtered[['transcript', 'transcript_version']] = clinvar_df_filtered['transcript'].str.split('.', n=1, expand=True).reindex(columns=[0, 1])
    clinvar_df_filtered['HGVSp'] = clinvar_df_filtered['HGVSp'].str.strip('()')
    clinvar_df_filtered['gene_name'] = clinvar_df_filtered['gene_name'].str.strip(')')

    # ==============================================================================================================
    # Clear parsed HGVSp and select target columns
    # ==============================================================================================================
    clinvar_df_short = (clinvar_df_filtered[['transcript', 'HGVSp', 'ClinicalSignificance']]
                    .dropna(how='any', axis=0)
                    .query('HGVSp.str.startswith("p.") and ~HGVSp.str.contains("fs|Ter|=|[?]") and ~HGVSp.str.endswith("del")', engine='python')) # Keep only missense variants

    # ==============================================================================================================
    # Extract protein_position and add new column
    # ==============================================================================================================
    clinvar_df_short['protein_position'] = (clinvar_df_short['HGVSp']
                                            .apply(extract_protein_position)
                                            .astype('Int64'))

    # ==============================================================================================================
    # Short ClinicalSignificance
    # ==============================================================================================================
    transitions = {
        'Uncertain significance': 'U',
        'Conflicting classifications of pathogenicity': 'C',
        'Likely benign': 'LB',
        'Likely pathogenic': 'LP',
        'Benign': 'B',
        'Pathogenic': 'P',
        'not provided': 'NP',
        'other': 'O',
        'drug response': 'DR',
        'no classification for the single variant': 'NC',
        'risk factor': 'RF',
        'association': 'As',
        'Affects': 'Af',
    }

    def replace_clin_sig(string, replace_dict):
        for key, value in replace_dict.items():
            string = string.replace(key, value)
        return string

    clinvar_df_short['ClinicalSignificance'] = clinvar_df_short['ClinicalSignificance'].apply(replace_clin_sig, args=(transitions, ))

    # ==============================================================================================================
    # Merge and replace RefSeq transcript by Ensembl transcripts
    # ==============================================================================================================
    if mapping_df:
        transcript_column, new_transcript_column = mapping_df.columns
        clinvar_df_short = (clinvar_df_short
                            .merge(mapping_df, how='left', left_on='transcript', right_on=transcript_column)
                            .dropna(subset=new_transcript_column)
                            .drop(columns=['transcript', transcript_column])
                            .rename(columns={new_transcript_column: 'transcript'}))


    # ==============================================================================================================
    # Rename columns
    # ==============================================================================================================
    clinvar_df_short = clinvar_df_short.rename(columns={'protein_position': 'aa_position', 'HGVSp': 'hgvsp', 'ClinicalSignificance': 'clinvar_clinical_significance'})
        

    # ==============================================================================================================
    # Group ClinicalSignificance by transcript and HGVSp
    # ==============================================================================================================
    clinvar_df_short = (clinvar_df_short.groupby(['transcript', 'aa_position', 'hgvsp'], as_index=False)['clinvar_clinical_significance']
                                .agg(lambda values: '+'.join(dict.fromkeys(
                                item.strip()
                                for value in values
                                for item in value.split(';')
                                if item.strip()
                            ))))

    # ==============================================================================================================
    # Sort columns order, values and save DF to TSV
    # ==============================================================================================================
    clinvar_df_short = (clinvar_df_short[['transcript', 'aa_position', 'hgvsp', 'clinvar_clinical_significance']]
                        .sort_values(by=['transcript', 'aa_position', 'hgvsp']))

    clinvar_df_short.to_csv(output_filepath, sep='\t', compression='gzip', index=False)

    return output_filepath


def to_hgvsp(value):
    '''N109S -> p.Asn109Ser'''
    return f'p.{seq3(value[0])}{value[1:-1]}{seq3(value[-1])}'


def prepare_alphamissense(input_filepath, output_filepath, mapping_dict, drop_version=False, write_mode='w', stats=True):
    input_variants_count = 0
    output_variants_count = 0
    unmapped_variants_count = 0
    unmapped_ids = set()

    transitions = {'pathogenic': 'P', 'ambiguous': 'A', 'benign': 'B', 'likely_benign': 'LB', 'likely_pathogenic': 'LP'}

    with gzip.open(input_filepath, 'rt') as input_file, gzip.open(output_filepath, f'{write_mode}t') as output_file:
        for row in input_file:
            row = row.rstrip('\r\n')
            if row and not row.startswith('#'):
                splitted_row = row.split('\t')
                if row.startswith(('uniprot_id', 'transcript_id')):
                    if write_mode == 'w':
                        splitted_row.insert(1, 'aa_position')
                        splitted_row[0], splitted_row[2] = 'transcript', 'hgvsp'
                        output_file.write('\t'.join(splitted_row) + '\n')
                        continue
                else:
                    transcript_id, protein_variant, am_pathogenicity, am_class = splitted_row
                    protein_position = int(protein_variant[1:-1])

                    if drop_version:
                        transcript_id = transcript_id.split('.')[0]

                    external_transcripts = mapping_dict.get(transcript_id, ())
                    for transcript in external_transcripts:
                        prepared_values = [transcript, protein_position, to_hgvsp(protein_variant), round(float(am_pathogenicity), 2), transitions[am_class]]
                        output_file.write('\t'.join(str(value) for value in prepared_values) + '\n')

                    # --------------------------------------------------------------------------------------------------------------
                    # Statistics collection
                    # --------------------------------------------------------------------------------------------------------------
                    if stats:
                        input_variants_count += 1
                        if external_transcripts:
                            output_variants_count += len(external_transcripts)
                        else:
                            unmapped_variants_count += 1
                            unmapped_ids.add(transcript_id)

    if stats:
        stats_output_filepath = output_filepath.removesuffix('.gz').removesuffix('.tsv') + '.stats.txt'
        with open(stats_output_filepath, write_mode) as stats_file:
            stats_file.write(f'Input variants count: {input_variants_count}' + '\n')
            stats_file.write(f'Output variants count: {output_variants_count}' + '\n')
            stats_file.write(f'Unmapped variants count: {unmapped_variants_count}' + '\n')
            stats_file.write(f'Unmapped IDs count: {len(unmapped_ids)}' + '\n')
            stats_file.write(f'Unmapped IDs: ' + ', '.join(sorted(unmapped_ids)) + '\n\n')

    return output_filepath


def merge_dbs(sources: list, output_filepath: str, memory_limit: int = 4, threads: int = 2, temp_directory: str | None = None):
    """
    Объединяет базы аннотаций из TSV-файлов по transcript, aa_position и hgvsp.

    В каждом источнике оставляет одну строку на ключ. Если строки с одинаковым
    ключом содержат разные значения, выбирает одну целую строку без установленного
    приоритета.

    Выполняет FULL OUTER JOIN, сортирует результат по ключевым столбцам
    и записывает его порциями в TSV, сжатый BGZF. Пропуски записываются
    как пустые поля. Исходные файлы не изменяются.

    Args:
        sources: Пути к исходным TSV-файлам, в том числе сжатым gzip.
            Первые три столбца: transcript, aa_position, hgvsp.
        output_filepath: Путь к выходному TSV-файлу в формате BGZF.
        memory_limit: Лимит памяти DuckDB в GB; не ограничивает всю память процесса.
        threads: Количество потоков DuckDB.
        temp_directory: Каталог для временных файлов DuckDB.
            По умолчанию — ~/duckdb_tmp.

    Returns:
        Путь к выходному файлу. Индекс tabix не создаётся.
    """

    if not temp_directory:
        temp_directory = str(Path.home() / 'duckdb_tmp')

    with duckdb.connect(config={
        'memory_limit': f'{memory_limit}GB',
        'threads': threads,
        'temp_directory': temp_directory,
        'preserve_insertion_order': False,
    }) as con:

        # Создаем таблицы для каждого источника (БД)
        for index, source in enumerate(sources):
            (con
            .read_csv(source,
                delimiter='\t',
                header=True,
                dtype={'aa_position': 'BIGINT'})
            .create_view(f'raw_source_{index}', replace=True))

            con.execute(f'''
                CREATE OR REPLACE VIEW source_{index} AS
                SELECT DISTINCT ON (transcript, aa_position, hgvsp) *
                FROM raw_source_{index}
            ''')

        # Собираем список столбцов каждого источника
        sources_columns = {
                f'source_{index}': con.table(f'source_{index}').columns
                for index in range(len(sources))
            }

        # Создаем команду для join всех переданных баз данных
        join_columns_sql = ', '.join(sources_columns['source_0'][:3])
        join_query = 'SELECT *\nFROM source_0\n'
        for index, source in enumerate(sources_columns):
            if index == 0:
                continue
            join_query += f'FULL OUTER JOIN {source}\nUSING ({join_columns_sql})\n'

        # Выполняем команду
        join_query += f'ORDER BY {join_columns_sql}\n'

        result = con.sql(join_query)

        # Сохраняем сразу в BGZ формате
        with pysam.BGZFile(output_filepath, 'w') as output_file:
            output_file.write(('\t'.join(result.columns) + '\n').encode('utf-8'))

            reader = result.to_arrow_reader(batch_size=100_000)

            for batch in reader:
                text = batch.to_pandas(types_mapper=pd.ArrowDtype).to_csv(
                    sep='\t',
                    index=False,
                    header=False,
                    na_rep='',
                )
                output_file.write(text.encode('utf-8'))

    return output_filepath


def index_annotations_dbs(input_filepath):
    pysam.tabix_index(
        input_filepath,
        seq_col=0,
        start_col=1,
        end_col=1,
        zerobased=False,
        line_skip=1,
        force=True,
    )
    