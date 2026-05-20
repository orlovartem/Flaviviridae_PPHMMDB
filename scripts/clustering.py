#!/usr/bin/env python
# coding: utf-8

import pandas as pd
from Bio import SeqIO
import resource
import subprocess


extracted_peptides_PATH = 'results/jackhmmer/ExtractedPeptides_jackhmmer.fasta'
bitscore_matrix_PATH = 'results/BitScoreMat.tsv'
clusters_file_PATH = 'results/ClustersBitscore.txt'
sample_info_PATH = 'results/sample_info.csv'
refseq_peptides_PATH = 'results/refseq_peptides.csv'
clustering_result_PATH = 'results/df_clusters.csv'
sample_peptides_PATH = 'results/sample_peptides.csv'
clusters_info_PATH = 'results/clusters_info.csv'
mcl_out_PATH = 'results/mcl_out.txt'

Evalue_PARAM = '1E-3'

df_sample_info = pd.read_csv(sample_info_PATH)
df_refseq_peptides = pd.read_csv(refseq_peptides_PATH)

blastp_cmd = [
    'blastp',
    '-query', extracted_peptides_PATH,
    '-subject', extracted_peptides_PATH,
    '-evalue', Evalue_PARAM,
    '-max_hsps', '1',
    '-outfmt', '7 qseqid sseqid bitscore',
    '-out', bitscore_matrix_PATH
]
with open(bitscore_matrix_PATH, 'w') as fout:
    process = subprocess.Popen(blastp_cmd, stdout=fout, stderr=subprocess.STDOUT)
    process.wait()

extracted_peptides = list(SeqIO.parse(extracted_peptides_PATH, 'fasta'))
extracted_peptides_ids = [rec.id for rec in extracted_peptides]

df_bitscore = pd.read_table(bitscore_matrix_PATH, comment="#", header=None)
df_bitscore.columns = ['qseqid', 'sseqid', 'bitscore']

mcl_cmd =[
    'mcl', bitscore_matrix_PATH,
    '--abc',
    '-o', clusters_file_PATH,
    '-I', '3.5'
]
with open(mcl_out_PATH, 'w') as fout:
    process = subprocess.Popen(mcl_cmd, stdout=fout, stderr=subprocess.STDOUT)
    process.wait()

df_clusters = pd.read_table(clusters_file_PATH, header=None)
df_clusters = (df_clusters
    .reset_index()
    .melt('index', range(0, df_clusters.shape[1]), value_name='sequence_name')
    .rename(columns={'index':'cluster'})
    .drop('variable', axis=1)
    .dropna()
    .sort_values('cluster')
    .reset_index(drop=True)
)

df_length_extracted = pd.DataFrame([(rec.id, len(rec)) for rec in extracted_peptides])
df_length_extracted.columns = ['sequence_name', 'length']
df_clusters = df_clusters.merge(df_length_extracted, how='left', on='sequence_name')
df_clusters['hit_id'] = df_clusters['sequence_name'].transform(lambda x: x.split('__')[0])

def seq_info(row):
    seq_name = row['sequence_name']
    genome_id = seq_name.split('|')[0]
    peptide_name = seq_name.split('|')[1].split('__')[0]
    species = seq_name.split('__')[1].split('query=')[0].strip('_')
    genus = df_sample_info.query('gbid == @genome_id')['genus'].iloc[0]
    query_id = seq_name.split('query=')[1]
    return [genome_id, peptide_name, species, genus, query_id]

df_clusters[['genome_id', 'peptide_name', 'species', 'genus', 'refseq_id']] = df_clusters.apply(seq_info, axis=1, result_type='expand')
df_clusters = pd.merge(
    df_clusters, 
    df_refseq_peptides, 
    how='left', 
    on=['refseq_id', 'peptide_name'], 
    suffixes=('_subject', '_query')
)

df_clusters['length_var_old'] = (df_clusters['length_query'] - df_clusters['length_subject'])/df_clusters['length_query']

df_clusters.to_csv(clustering_result_PATH, index=None)

df_sample_peptides = (
    df_clusters[['genome_id', 'peptide_name', 'refseq_id']]
    .reset_index()
    .pivot(columns='peptide_name', index=['index', 'genome_id'], values='refseq_id')
    .groupby('genome_id')
    .agg('first')
    .merge(df_clusters[['genome_id', 'genus_subject']], on='genome_id')
    .merge(df_clusters
           .groupby('genome_id')
           .agg({'peptide_name':'nunique'})
           .reset_index(),
           on='genome_id')
    .rename(columns={'peptide_name': 'n_peptides'})
    .drop_duplicates()
    .sort_values(['genus_subject', 'n_peptides'])
    .reset_index(drop=True)
)

df_sample_peptides.insert(1, 'n_peptides', df_sample_peptides.pop('n_peptides'))
df_sample_peptides.insert(1, 'genus_subject', df_sample_peptides.pop('genus_subject'))
df_sample_peptides.to_csv(sample_peptides_PATH)

df_clusters_info = (
    df_clusters
    .groupby(['cluster', 'genus_query', 'peptide_name'])
    .agg({'hit_id': 'count'})
    .rename(columns={'hit_id': 'n'})
)
df_clusters_info.to_csv(clusters_info_PATH)

