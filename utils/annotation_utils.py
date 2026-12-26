import re
import pandas as pd
from urllib.parse import unquote
import gzip
import pysam
from Bio import SeqIO
from Bio.SeqUtils import seq3
import json


def parse_hgvsp(value):
    # Убираем идентификатор белка и декодируем URL-символы.
    hgvsp = unquote(value).rsplit(':', 1)[-1]

    # p.(Met545Glu) → Met545Glu
    change = hgvsp.removeprefix('p.').removeprefix('(').removesuffix(')')

    # Одиночная аминокислотная замена.
    substitution = re.fullmatch(
        r'(?P<ref>[A-Z][a-z]{2})(?P<pos>\d+)(?P<alt>[A-Z][a-z]{2})',
        change,
    )

    if substitution:
        ref, pos, alt = substitution.group('ref', 'pos', 'alt')

        return {
            'type': 'substitution',
            'start': int(pos),
            'end': int(pos),
            'ref_start': ref,
            'ref_end': ref,
            'ref_length': 1,
            'ref': [ref],
            'alt': [alt],
        }

    # Стандартная запись delins: p.Asp66_Leu67delinsPheVal.
    delins = re.fullmatch(
        r'(?P<ref_start>[A-Z][a-z]{2})(?P<start>\d+)'
        r'(?:_(?P<ref_end>[A-Z][a-z]{2})(?P<end>\d+))?'
        r'delins(?P<alt>(?:[A-Z][a-z]{2})+)',
        change,
    )

    if delins:
        fields = delins.groupdict()
        start = int(fields['start'])
        end = int(fields['end'] or fields['start'])
        ref_length = end - start + 1

        if end < start:
            raise ValueError(f'Invalid HGVSp range: {value}')

        if ref_length == 1:
            ref = [fields['ref_start']]
        else:
            ref = ([fields['ref_start']] + [None] * (ref_length - 2) + [fields['ref_end']])

        return {
            'type': 'delins',
            'start': start,
            'end': end,
            'ref_start': ref[0],
            'ref_end': ref[-1],
            'ref_length': ref_length,
            'ref': ref,
            'alt': re.findall(r'[A-Z][a-z]{2}', fields['alt']),
        }

    # Компактная запись SnpEff: p.AspLeu66PheVal.
    multiple_substitution = re.fullmatch(
        r'(?P<ref>(?:[A-Z][a-z]{2}){2,})'
        r'(?P<start>\d+)'
        r'(?P<alt>(?:[A-Z][a-z]{2})+)',
        change,
    )

    if multiple_substitution:
        ref = re.findall(r'[A-Z][a-z]{2}', multiple_substitution['ref'])
        alt = re.findall(r'[A-Z][a-z]{2}', multiple_substitution['alt'])
        start = int(multiple_substitution['start'])

        return {
            'type': 'delins',
            'start': start,
            'end': start + len(ref) - 1,
            'ref_start': ref[0],
            'ref_end': ref[-1],
            'ref_length': len(ref),
            'ref': ref,
            'alt': alt,
        }

    raise ValueError(f'Unsupported HGVSp: {value}')


def cis2mnv_annotate(input_vcf_filepath, db_filepath, output_vcf_filepath, protein_fasta_filepath=None, transcript_id_to_protein_id_mappings_filepath=None, data_types=None, aggregation_types=None, drop_version=None):
    with gzip.open(db_filepath, 'rt') as db_file:
        db_columns = db_file.readline().rstrip('\r\n').lstrip('#').split('\t')

    with pysam.VariantFile(input_vcf_filepath) as input_vcf, pysam.TabixFile(db_filepath) as db:
        # Открываем базу с аннотациями
        db_transcripts = set(db.contigs)

        # Определеяем как называется поле аннотации в INFO
        if 'CSQ' in input_vcf.header.info: # VEP
            annotation_field = 'CSQ'
        elif 'ANN' in input_vcf.header.info: # SnpEff
            annotation_field = 'ANN'
        else:
            raise ValueError("VCF doesn't contain VEP (CSQ) or SnpEff (ANN) annotation field")

        description = input_vcf.header.info[annotation_field].description
        columns = [column.strip() for column in description.rsplit(': ', 1)[-1].strip("' ").split('|')]

        # Выбираем формат нужных полей зависящих от используемого аннотатора - SnpEff / VEP
        if 'Feature_ID' in columns: # SnpEff
            transcript_field, consequence_field, hgvsp_field, protein_position_field = ['Feature_ID', 'Annotation', 'HGVS.p', 'AA.pos / AA.length']
        elif 'Feature' in columns: # VEP
            transcript_field, consequence_field, hgvsp_field, protein_position_field = ['Feature', 'Consequence', 'HGVSp', 'Protein_position']
        else:
            raise ValueError("Anootation fields don't match either SnpEff or VEP")

        exclusion_consequences = {
                'frameshift_variant', 'inframe_insertion', 'inframe_deletion', 'protein_altering_variant', 'start_lost', 'stop_lost', 'stop_gained', # VEP: https://jun2026.archive.ensembl.org/info/genome/variation/prediction/predicted_data.html
                'frameshift_variant', 'conservative_inframe_insertion', 'disruptive_inframe_insertion', 'conservative_inframe_deletion', 'disruptive_inframe_deletion', 'stop_gained' # SnpEff: https://pcingola.github.io/SnpEff/snpeff/inputoutput/#eff-field-vcf-output-files
            }

        if protein_fasta_filepath:
            with open(transcript_id_to_protein_id_mappings_filepath, encoding='utf-8') as file:
                transcripts_to_protein = json.load(file)
            proteins = SeqIO.index(str(protein_fasta_filepath), 'fasta')

        output_header = input_vcf.header.copy()
        output_header.info.add('cis2mnv', number='.', type='String', description=('Annotations of cis2mnv. Format: ' + '|'.join(db_columns)))
        with pysam.VariantFile(output_vcf_filepath, 'wz', header=output_header) as output_vcf:
            for variant in input_vcf:
                transcripts_annotations = [] # Сюда побираются аннотации для каждого транскрипта output_annotation
                for annotation in variant.info.get(annotation_field, ()):
                    fields = dict(zip(columns, [field.strip() for field in annotation.split('|')]))

                    original_transcript = fields[transcript_field]
                    transcript = fields[transcript_field].split('.')[0] if drop_version else fields[transcript_field]
                    consequence = fields.get(consequence_field, '')
                    consequences = set(consequence.split('&'))
                    hgvsp = fields.get(hgvsp_field, '').split(':', 1)[-1]

                    #==============================================================================================================
                    #==============================================================================================================
                    if not hgvsp or transcript not in db_transcripts:
                        output_annotation = ['']*len(db_columns)
                    else:
                        hgvsp_annotations_matches = [] # Сюда собирается аннотация для текущего транскрипта. Список нужен для последующей аггрегации значений аннотации всех аминокислотных замен если их больше ондой.
                        if 'missense_variant' in consequences and not exclusion_consequences & consequences:
                            hgvsp_parsed = parse_hgvsp(hgvsp)
                            protein_position = hgvsp_parsed['start']
                            
                            # В случаях когда у нас inframe MNV с количеством меняемых аминокислот больше чем 2 (HGVSp ref не прописывает больше двух, только перую и последнюю) мы обращаемся в protein fasta для восстановления референсной аминокислотной последовательности (если передана).
                            if hgvsp_parsed['ref_length'] > 2 and protein_fasta_filepath:
                                protein_id = transcripts_to_protein[transcript]
                                protein_sequence = proteins[protein_id].seq
                                ref_sequence = protein_sequence[hgvsp_parsed['start'] - 1:hgvsp_parsed['end']]
                                hgvsp_parsed['ref'] = [seq3(aa) for aa in str(ref_sequence)]
            
                            # Здесь каждная аминокислота в inframe MNV обрабаывается независимо, а не весь inframe MNV целиком. Собираем все в hgvsp_annotations_matches и на следующем этапе аггрегируем.
                            for protein_position, (aa_change_ref, aa_change_alt) in enumerate(zip(hgvsp_parsed['ref'], hgvsp_parsed['alt']), start=hgvsp_parsed['start']):
                                if aa_change_ref is None or aa_change_ref == aa_change_alt:
                                    continue
                                current_hgvsp = f'p.{aa_change_ref}{protein_position}{aa_change_alt}'
                                for db_row in db.fetch(transcript, protein_position - 1, protein_position):
                                    db_fields = db_row.split('\t')
                                    if db_fields[2] == current_hgvsp:
                                        db_fields[2] = hgvsp
                                        hgvsp_annotations_matches.append(db_fields)
                        else:
                            protein_position = fields.get(protein_position_field, '').split('/')[0].split('-')[0] # SnpEff и VEP могут иметь разные форматы записи позиции, поэтому унифицируем. SnpEff:c.89_94delTCGTCTinsGCGGGGG|p.Leu30fs|356/3494|89/2736. VEP: ENST00000397238.7:c.89_94delinsGCGGGGG|ENSP00000380413.1:p.Leu30ArgfsTer100|356-361|89-94.
                            if protein_position.isdecimal():
                                protein_position = int(protein_position)
                                for db_row in db.fetch(transcript, protein_position - 1, protein_position):
                                    db_fields = db_row.split('\t')
                                    if db_fields[2] == hgvsp:
                                        hgvsp_annotations_matches.append(db_fields)

                        #==============================================================================================================
                        #==============================================================================================================
                        # Создание DF из hgvsp_annotations_matches
                        hgvsp_annotations_matches_df = pd.DataFrame(hgvsp_annotations_matches, columns=db_columns)

                        # Преобразование типа данных (если передано) для корректной аггрегации данных
                        data_types = data_types or {}
                        hgvsp_annotations_matches_df = (
                            pd.DataFrame(hgvsp_annotations_matches, columns=db_columns)
                            .replace({'': pd.NA, '.': pd.NA})
                            .astype(data_types)
                        )
        
                        # Если в aggregation_types не задан тип аггрегации, то применяется join.
                        aggregation_types = aggregation_types or {}

                        aggregations = {
                            column: (
                                (lambda values: '&'.join(values.dropna().astype(str)))
                                if aggregation_types.get(column, 'join') == 'join'
                                else aggregation_types[column]
                            )
                            for column in hgvsp_annotations_matches_df.columns
                            if column != 'transcript'
                        }
        
                        # Аггрегация
                        hgvsp_annotations_matches_df_agg = (
                            hgvsp_annotations_matches_df
                            .groupby('transcript', as_index=False)
                            .agg(aggregations)
                        )
        
                        if len(hgvsp_annotations_matches_df_agg) > 0:
                            output_annotation = hgvsp_annotations_matches_df_agg.iloc[0].tolist()
                        else:
                            output_annotation = ['']*len(db_columns)

                    output_annotation[0] = original_transcript
                    transcripts_annotations.append('|'.join(
                        '' if pd.isna(value) else str(value)
                        for value in output_annotation
                    ))

                #==============================================================================================================
                #==============================================================================================================
                variant.translate(output_header)
                variant.info['cis2mnv'] = tuple(transcripts_annotations)
                output_vcf.write(variant)
                
    return output_vcf_filepath