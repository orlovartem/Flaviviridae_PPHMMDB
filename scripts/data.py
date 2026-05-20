#!/usr/bin/env python
# coding: utf-8

import os
import pandas as pd
from Bio import Entrez, SeqIO

if not os.path.exists('results/'):
    os.makedirs('results/')

data_vmr = pd.read_excel(
    'data/VMR_MSL39.v2_20240920.xlsx', 
    sheet_name='VMR MSL39', 
    index_col=0
    )

data_vmr.columns = (
    data_vmr.columns
    .str.lower()
    .str.replace(' ', '_')
    )

df_refseq = (
    data_vmr
    .query('(family == "Flaviviridae") and (genome_coverage in ["Complete genome", "Coding-complete genome"])')
    .dropna(subset=['virus_refseq_accession'])
    .reset_index(drop=True)
    )

df_refseq_species = (
    df_refseq
    .groupby(['genus', 
              'virus_name_abbreviation(s)', 
              'virus_genbank_accession'])
    .agg({'virus_name(s)': 'first',
          'virus_refseq_accession': 'first', 
          'isolate_sort': 'count'})
    .rename(columns={'isolate_sort': 'n'})
)

df_refseq_species.to_csv('results/refseq_species.csv')

refseq_gb_format_PATH = "results/flavi_refseq.gb"
Entrez.email = 'A.N.Other@example.com'
handle = Entrez.efetch(
    db="nucleotide", 
    id=df_refseq['virus_refseq_accession'], 
    rettype="gb", 
    retmode="text"
    )

with open(refseq_gb_format_PATH, "w") as fout:
    fout.write(handle.read())
