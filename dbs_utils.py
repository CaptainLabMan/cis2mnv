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


def prepare_clinvar(input_filpath, output_filepath, assembly='GRCh38', transcripts_set='refseq', mapping_table_filepath=None):
    '''available assemblies: GRCh37 / GRCh38
    available transcripts: refseq / ensembl'''

    if transcripts_set not in {'refseq', 'ensembl'}:
        raise ValueError('transcripts_set must be refseq or ensembl')

    if transcripts_set == 'ensembl' and not mapping_table_filepath:
        raise ValueError('Ensembl transcripts require mapping table')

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
    if transcripts_set == 'ensembl':
        ensembl_refseq_df = pd.read_parquet(mapping_table_filepath)
        clinvar_df_short = (clinvar_df_short
                            .merge(ensembl_refseq_df, how='left', left_on='transcript', right_on='refseq_id')
                            .dropna(subset='ensembl_id')
                            .drop(columns=['transcript', 'refseq_id'])
                            .rename(columns={'ensembl_id': 'transcript'}))

    # ==============================================================================================================
    # Group ClinicalSignificance by transcript and HGVSp
    # ==============================================================================================================
    clinvar_df_short = (clinvar_df_short.groupby(['transcript', 'protein_position', 'HGVSp'], as_index=False)['ClinicalSignificance']
                                .agg(lambda values: '; '.join(dict.fromkeys(
                                item.strip()
                                for value in values
                                for item in value.split(';')
                                if item.strip()
                            ))))

    # ==============================================================================================================
    # Sort columns order, values and save DF to TSV
    # ==============================================================================================================
    clinvar_df_short = (clinvar_df_short[['transcript', 'protein_position', 'HGVSp', 'ClinicalSignificance']]
                        .sort_values(by=['transcript', 'protein_position', 'HGVSp']))

    clinvar_df_short.to_csv(output_filepath, sep='\t', compression='gzip', index=False)

    return output_filepath


def to_hgvsp(value):
    '''N109S -> p.Asn109Ser'''
    return f'p.{seq3(value[0])}{value[1:-1]}{seq3(value[-1])}'


def prepare_alphamissense(input_filepath, output_filepath, mapping_dict, stats=True):
    input_variants_count = 0
    output_variants_count = 0
    unmapped_variants_count = 0
    unmapped_ids = set()

    transitions = {'pathogenic': 'P', 'ambiguous': 'A', 'benign': 'B'}

    with gzip.open(input_filepath, 'rt') as input_file, gzip.open(output_filepath, 'wt') as output_file:
        for row in input_file:
            row = row.rstrip('\r\n')
            if row and not row.startswith('#'):
                splitted_row = row.split('\t')
                if row.startswith('uniprot_id'):
                    splitted_row.insert(1, 'protein_position')
                    splitted_row[0], splitted_row[2] = 'transcript', 'HGVSp'
                    output_file.write('\t'.join(splitted_row) + '\n')
                else:
                    uniprot_id, protein_variant, am_pathogenicity, am_class = splitted_row
                    protein_position = extract_protein_position(protein_variant)

                    external_transcripts = mapping_dict.get(uniprot_id, ())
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
                            unmapped_ids.add(uniprot_id)

    if stats:
        stats_output_filepath = output_filepath.removesuffix('.gz').removesuffix('.tsv') + '.stats.txt'
        with open(stats_output_filepath, 'w') as stats_file:
            stats_file.write(f'Input variants count: {input_variants_count}' + '\n')
            stats_file.write(f'Output variants count: {output_variants_count}' + '\n')
            stats_file.write(f'Unmapped variants count: {unmapped_variants_count}' + '\n')
            stats_file.write(f'Unmapped IDs count: {len(unmapped_ids)}' + '\n')
            stats_file.write(f'Unmapped IDs: ' + ', '.join(sorted(unmapped_ids)) + '\n')

    return output_filepath


def merge_dbs(sources: list, output_filepath: str, memory_limit: int = 4, threads: int = 2, temp_directory: str | None = None):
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
                dtype={'protein_position': 'BIGINT'})
            .distinct()
            .create_view(f'source_{index}', replace=True))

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
    
    
