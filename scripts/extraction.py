#!/usr/bin/env python
# coding: utf-8

import pandas as pd
from Bio import Entrez
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord
from Bio.Seq import Seq
import json
from copy import deepcopy
from itertools import filterfalse
import re
import os
import subprocess

if not os.path.exists('results/jackhmmer'):
    os.makedirs('results/jackhmmer')

refseq_gb_format_PATH = 'results/flavi_refseq.gb'
refseq_seqrecords = list(SeqIO.parse(refseq_gb_format_PATH, 'gb'))

extraction_config_PATH = 'data/extraction_config.json'

with open(extraction_config_PATH, 'r') as f:
    extraction_config = json.load(f)
    (
        peptides_labels_dict, 
        seqs_to_split, 
        peptides_to_remove, 
        custom_peptides
    ) = (
        extraction_config['peptides_labels'],
        extraction_config['seqs_to_split'],
        extraction_config['peptides_to_remove'],
        extraction_config['custom_peptides']
    )

df_refseq_species_PATH = 'results/refseq_species.csv'
df_refseq_species = pd.read_csv(df_refseq_species_PATH)

sample_info_PATH = 'results/sample_info.csv'
refseq_peptides_PATH = 'results/refseq_peptides.csv'
refseq_peptides_pivot_PATH = 'results/refseq_peptides_pivot.csv'
custom_peptides_PATH = 'results/custom_peptides.gb'
custom_peptides_fasta_PATH = 'results/custom_peptides.fasta'

def get_mature_peptides_from_seqrec(rec):
    matpeptides_seqrecs = list(map(lambda x: x.extract(rec),
        list(
            filter(
                lambda x: (x.type=='mat_peptide' and len(x.location.parts)==1),
                rec.features)
        )
    ))
    res = list()
    for seqrec in matpeptides_seqrecs:
        description = seqrec.features[0].qualifiers['product'][0].replace(' ', '_')
        description += '__'
        description += rec.annotations['taxonomy'][-1].replace(' ', '_')
        seqrec = seqrec.translate(id=True, name=True)
        seqrec.description = description
        seqrec.id += f'|{description}'
        res.append(seqrec)
    return res

mature_peptides = list()
for seqrec in refseq_seqrecords:
    mature_peptides.extend(
        get_mature_peptides_from_seqrec(seqrec)
    )

Entrez.email = "A.N.Other@example.com" 
stream = Entrez.efetch(db="nucleotide", id=",".join(custom_peptides.keys()), rettype="gb", retmode="text")
with open(custom_peptides_PATH, 'w') as f:
    f.write(stream.read())

custom_peptides_seqrecs = list(SeqIO.parse(custom_peptides_PATH, format='genbank'))
for i, rec in enumerate(custom_peptides_seqrecs):
    if '|' in rec.id:
        continue
    if custom_peptides[rec.id] == 'product':
        peptide_name = list(filter(lambda x: x.type=='CDS', rec.features))[0].qualifiers['product'][0]
        taxa_name = '_'.join(rec.annotations['taxonomy'][-1].split(' '))
        custom_peptides_seqrecs[i].seq = rec.seq.translate()
        custom_peptides_seqrecs[i].id = rec.id + '|' + peptide_name + '__' + taxa_name
    elif custom_peptides[rec.id] == 'mature_peptide':
        custom_peptides_seqrecs += get_mature_peptides_from_seqrec(custom_peptides_seqrecs[i])
        custom_peptides_seqrecs[-1].description = 'custom'
        custom_peptides_seqrecs[-2].description = 'custom'
        custom_peptides_seqrecs.pop(-3)

mature_peptides += custom_peptides_seqrecs

df_peptide_labels = pd.DataFrame({'new': peptides_labels_dict.keys(), 'old':peptides_labels_dict.values()})
df_peptide_labels = (
    df_peptide_labels['old']
    .apply(pd.Series)
    .merge(df_peptide_labels, right_index = True, left_index = True)
)
df_peptide_labels = (
    df_peptide_labels
    .melt(id_vars=['new'], 
          value_vars=list(range(df_peptide_labels.columns.size-2)))
    .dropna()
)

c = 0
for rec in mature_peptides:
    old_peptide_name = rec.id.split('|')[1].split('__')[0]
    if old_peptide_name in set(df_peptide_labels['new']):
        pass
    elif old_peptide_name not in set(df_peptide_labels['value']):
        c += 1
    else:
        new_peptide_name = df_peptide_labels.query('value == @old_peptide_name')['new'].iloc[0]
        rec.id = rec.id.replace(old_peptide_name, new_peptide_name)

mature_peptides_ids = [rec.id for rec in mature_peptides]

for rec in mature_peptides:
    for seqid in seqs_to_split.keys():
        if rec.id.startswith(seqid):
            seqname1, seqname2, cleavage_pos = seqs_to_split[seqid]
            rec1, rec2 = deepcopy(rec), deepcopy(rec)
            rec1.id, rec1.seq = seqname1 + '__' + rec1.id.split('__')[1], rec1.seq[:cleavage_pos]
            rec2.id, rec2.seq = seqname2 + '__' + rec2.id.split('__')[1], rec2.seq[cleavage_pos:]
            if rec1.id not in mature_peptides_ids:
                mature_peptides.append(rec1)
            if rec2.id not in mature_peptides_ids:
                mature_peptides.append(rec2)

mature_peptides = list(filterfalse(lambda rec: (rec.id
                                                .split('|')[1]
                                                .split('__')[0]
                                               ) 
                                   in peptides_to_remove, mature_peptides))

mature_peptides_fasta_PATH = 'results/MaturePeptides.fasta'

n = SeqIO.write(mature_peptides, mature_peptides_fasta_PATH, 'fasta')

df_refseq_peptides = pd.DataFrame(
    [
        [rec.id.split('|')[0], 
         rec.id.split('|')[1].split('__')[0], 
         rec.id.split('__')[1].split('_')[0], 
         len(rec)] 
        for rec in mature_peptides
    ]
)

df_refseq_peptides.columns = ['refseq_id', 'peptide_name', 'genus', 'length']
df_refseq_peptides['refseq_id_short'] = df_refseq_peptides['refseq_id'].apply(lambda x: x.split('.')[0])
df_refseq_peptides = (df_refseq_peptides
                      .merge(df_refseq_species.reset_index()[['virus_refseq_accession', 'virus_name(s)']],
                             how='left',
                             left_on='refseq_id_short', 
                             right_on='virus_refseq_accession')
                      .drop(['virus_refseq_accession', 'refseq_id_short'], axis=1)
                     )
df_refseq_peptides = df_refseq_peptides[['refseq_id', 'genus', 'virus_name(s)', 'peptide_name', 'length']]
df_refseq_peptides.fillna('nan', inplace=True)
df_refseq_peptides.to_csv(refseq_peptides_PATH)

df_refseq_peptides_pivot = (
    df_refseq_peptides
    .merge(df_refseq_peptides
           .groupby('refseq_id')
           .agg({'peptide_name':'count'})
           .rename(columns={'peptide_name': 'n_peptides'}), 
           how='inner', 
           on='refseq_id')
    .groupby(['refseq_id','genus','virus_name(s)', 'peptide_name', 'n_peptides'], 
             as_index=False)
    .agg({'length': 'first'})
    .pivot(columns='peptide_name', 
           index=['refseq_id', 'genus', 'virus_name(s)', 'n_peptides'], 
           values='length')
    .fillna(0)
    .sort_values(by='genus')
)

cols = df_refseq_peptides_pivot.columns
df_refseq_peptides_pivot[cols] = df_refseq_peptides_pivot[cols].apply(
    lambda _: pd.to_numeric(_, 
                            downcast='integer', 
                            errors='raise'
                           )
)

df_refseq_peptides_pivot.to_csv(refseq_peptides_pivot_PATH)

sample_PATH = 'data/flavi_all.gb'
cds_PATH = 'results/flavi_cds.fasta'
cds_SeqRecords = []
for rec in SeqIO.parse(sample_PATH, 'genbank'):
    features = list(map(lambda x: x.type, rec.features))
    if not 'CDS' in features:
        continue
    cds = [_ for _ in rec.features if _.type == 'CDS'][0].qualifiers
    seqid = rec.id + '|' + cds['protein_id'][0]
    taxa = rec.annotations['taxonomy'][-1] + ' ' +  rec.annotations['organism']
    try:
        description = taxa + ', ' + cds['product'][0]
    except KeyError:
        description = taxa + ', ' + cds['note'][0]
    cds_SeqRecords.append(SeqRecord(id=seqid,  
                                    seq=Seq(cds['translation'][0]), 
                                    description=description))
SeqIO.write(cds_SeqRecords, cds_PATH, 'fasta')

cds_1500nt_PATH = 'results/flavi_cds_1500nt.fasta'
cds_SeqRecords_1500nt = list(filter(lambda rec: len(rec)>1500, cds_SeqRecords))
SeqIO.write(
    cds_SeqRecords_1500nt, 
    cds_1500nt_PATH, 'fasta')

sample_info = {'gbid': [], 'genus': []}
for rec in list(SeqIO.parse(sample_PATH, 'genbank')):
    sample_info['gbid'].append(rec.id)
    try:
        genus = rec.annotations['taxonomy'][-1].split(' ')[0]
    except KeyError:
        genus = 'unknown'
    sample_info['genus'].append(genus)
df_sample_info = pd.DataFrame(sample_info)

df_sample_info.to_csv(sample_info_PATH)

out_jackhmmer_PATH = 'results/jackhmmer/jackhmmer_cds.out'
table_jackhmmer_PATH = 'results/jackhmmer/jackhmmer_cds_tblout.txt'
domaintable_jackhmmer_PATH = 'results/jackhmmer/jackhmmer_cds_domtblout.txt'
jackmmer_evalue = '1E-3'

jackhmmer_cmd = [
    'jackhmmer',
    '-E', jackmmer_evalue,
    '--noali',
    '--domtblout', domaintable_jackhmmer_PATH,
    '--tblout', table_jackhmmer_PATH,
    mature_peptides_fasta_PATH,
    cds_1500nt_PATH
]

with open(out_jackhmmer_PATH, 'w') as fout:
    process = subprocess.Popen(jackhmmer_cmd, stdout=fout, stderr=subprocess.STDOUT)
    process.wait()

header = 'target_name target_accession target_len query_name query_accession query_len e-value_full score_full bias_full domain_i domain_n c_e-value_domain i_e-value_domain score_domain bias_domain hmm_from hmm_to ali_from ali_to env_from env_to acc'
header = header.split(' ')
data_jackhmmer = pd.read_table(domaintable_jackhmmer_PATH, skiprows=3, skipfooter=10, header=None, engine='python')
df_jackhmmer = pd.DataFrame(data_jackhmmer[0].apply(lambda row: re.split(r'\s+', row)[:22]).to_list())
df_jackhmmer.columns = header
df_jackhmmer['target_genus'] = data_jackhmmer[0].apply(lambda row: re.split(r'\s+', row)[22:]).str[0]
df_jackhmmer['description'] = data_jackhmmer[0].apply(lambda row: re.split(r'\s+', row)[22:]).apply(' '.join)
df_jackhmmer['peptide'] = df_jackhmmer['query_name'].apply(lambda row: row.split('|')[1].split('__')[0])
df_jackhmmer['query_genus'] = df_jackhmmer['query_name'].apply(lambda row: row.split('|')[1].split('__')[1])
df_jackhmmer.drop(labels=['target_accession', 'query_accession'], axis=1, inplace=True)
df_jackhmmer = df_jackhmmer.astype({
                      'target_len': 'int',
                      'query_len': 'int',
                      'e-value_full': 'float',
                      'score_full': 'float',
                      'bias_full': 'float',
                      'domain_i': 'int',
                      'domain_n': 'int',
                      'c_e-value_domain': 'float',
                      'i_e-value_domain': 'float',
                      'score_domain': 'float',
                      'bias_domain': 'float',
                      'hmm_from': 'int',
                      'hmm_to': 'int',
                      'ali_from': 'int',
                      'ali_to': 'int',
                      'env_from': 'int',
                      'env_to': 'int',
                      'acc': 'float'
                     })
df_jackhmmer = (
    df_jackhmmer
    .sort_values('score_domain', ascending=False)
    .drop_duplicates(subset=['target_name', 'peptide'], keep='first')
    .reset_index(drop=True)
)

df_jackhmmer.to_csv('results/jackhmmer/jackhmmer_prepared.tsv', sep='\t')

df_jackhmmer['hmm_len'] = df_jackhmmer['hmm_to'] - df_jackhmmer['hmm_from'] + 1
df_jackhmmer['ali_len'] = df_jackhmmer['ali_to'] - df_jackhmmer['ali_from'] + 1
df_jackhmmer['delta'] = df_jackhmmer['ali_len'] - df_jackhmmer['hmm_len']
df_jackhmmer.sort_values(by='delta').iloc[-1]

data_subject_peptides = df_jackhmmer[['target_name', 'peptide', 'target_genus', 'description']]
data_subject_peptides = data_subject_peptides.merge(data_subject_peptides.groupby('target_name').agg({'peptide': 'nunique'}).rename(columns={'peptide': 'n_peptides'}), on='target_name')
df_subject_peptides_pivot = (
    data_subject_peptides
    .drop_duplicates()
    .reset_index(drop=True)
    .pivot(index='target_name', columns='peptide', values='peptide')
    .fillna(0)
    .merge(data_subject_peptides[['target_name', 'n_peptides', 'target_genus', 'description']], 
           on='target_name')
    .drop_duplicates()
    .sort_values(by=['target_genus', 'n_peptides'])
    .reset_index(drop=True)
)
cols = ['target_name', 'n_peptides', 'target_genus', 'description']
df_subject_peptides_pivot = df_subject_peptides_pivot[cols + [c for c in df_subject_peptides_pivot if c not in cols]]
df_subject_peptides_pivot.to_csv('results/jackhmmer/subject_peptides_pivot_jackhmmer.csv', index=False)

sample = list(SeqIO.parse(cds_1500nt_PATH, 'fasta'))

def make_SeqRecord(row, sample=sample):
    query_name = row['query_name']
    target_name = row['target_name']
    coords = (row['env_from']-1, row['env_to'])
    seqrec = list(filter(lambda x: x.id==target_name, sample))[0][coords[0]:coords[1]]
    seqrec.id = seqrec.id.split('|')[0] + '|' + query_name.split('|')[1] + '_' + 'query=' + query_name.split('|')[0]
    seqrec.name = seqrec.id
    seqrec.description = 'coords ' + str(coords)
    return seqrec

extracted_peptides_PATH = 'results/jackhmmer/ExtractedPeptides_jackhmmer.fasta'
extracted_seqs = list(df_jackhmmer.agg(lambda x: make_SeqRecord(x), axis=1))

SeqIO.write(extracted_seqs, extracted_peptides_PATH, 'fasta')

