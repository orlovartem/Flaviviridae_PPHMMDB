#!/usr/bin/env python
# coding: utf-8

import os
import subprocess
import re
import warnings
import  pandas as pd
import numpy as np
from Bio import SeqIO
from Bio import BiopythonWarning
from Bio.SeqRecord import SeqRecord
import shutil
from pathlib import Path


Alignments_DIR = 'results/alignments/'
PPHMMs_DIR = 'results/PPHMMs/'
PPHMMDB_DIR = 'results/PPHMMDB/'
PPHMMDB_PATH = PPHMMDB_DIR + 'PPHMMDB.hmm'
sample_PATH = 'data/flavi_all.gb'
cds_1500nt_PATH = 'results/flavi_cds_1500nt.fasta'
profiles_PATH = 'results/profiles_signals.csv'
clustering_result_PATH = 'results/df_clusters.csv'
SignatureMatrix_PATH = 'results/signature_mat.csv'

sample = list(SeqIO.parse(sample_PATH, 'genbank'))
sample_cds = list(SeqIO.parse(cds_1500nt_PATH, 'fasta'))
df_clusters = pd.read_csv(clustering_result_PATH)

Eval_Cutoff = 1E-3

if PPHMMs_DIR.split('results/')[1].strip('/') in os.listdir('results'):
    shutil.rmtree(PPHMMs_DIR)
os.makedirs(PPHMMs_DIR)

Alignments_LIST = [f for f in os.listdir(Alignments_DIR) if f.endswith('.fasta')]

for i, Aln in enumerate(Alignments_LIST):
    print(f'{i+1}/{len(Alignments_LIST)}', end='\r')
    Aln_i = Aln.split('_')[1]
    Aln_FILE = Alignments_DIR + Aln
    PPHMM_FILE = PPHMMs_DIR + f'PPHMM_{Aln_i}.hmm'
    hmmbuild_cmd = ['hmmbuild', 
                    PPHMM_FILE, 
                    Aln_FILE]
    _ = subprocess.Popen(hmmbuild_cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    out = _.communicate()


if PPHMMDB_DIR.split('results/')[1].strip('/') in os.listdir('results'):
    shutil.rmtree(PPHMMDB_DIR)
os.makedirs(PPHMMDB_DIR)

os.environ['PPHMMDB_PATH'] = PPHMMDB_PATH
with open(PPHMMDB_PATH, 'w') as fout:
    for hmm_file in Path(PPHMMs_DIR).rglob('*.hmm'):
        fout.write(hmm_file.read_text())

hmmpress_cmd = [
    'hmmpress', PPHMMDB_PATH
]
_ = subprocess.Popen(hmmpress_cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
out = _.communicate()

if 'PPHMM_Scan' in os.listdir('results'):
    shutil.rmtree('results/PPHMM_Scan')
os.makedirs('results/PPHMM_Scan')

warnings.simplefilter('ignore', BiopythonWarning)

filtered_gb_ids = list([rec.id.split('|')[0] for rec in sample_cds])
filtered_sample = list(filter(lambda gbrec: gbrec.id in filtered_gb_ids, sample))

PPHMM_Scan_OUT = 'results/PPHMM_Scan/PPHMMScanOut_ID.txt'
PPHMM_Scan_DIR = '/'.join(PPHMM_Scan_OUT.split('/')[:-1])

N_PPHMMs = len(os.listdir(PPHMMs_DIR))
SignatureTable = np.empty((0, N_PPHMMs))
FeatureValue_List = np.zeros(N_PPHMMs)

total = len(filtered_sample)
GenBankIDs_List = []

for f in os.listdir(PPHMM_Scan_DIR):
    if f.endswith('.txt'):
        os.remove(PPHMM_Scan_DIR + '/'+ f)
    else:
        continue

for i, rec in enumerate(filtered_sample):
    GenBankIDs_List.append(rec.id)
    print(f'{i+1}/{total}', end='\r')
    ProtSeq1 = SeqRecord(rec.seq[0:].translate(),id=rec.id+'_1')
    ProtSeq2 = SeqRecord(rec.seq[1:].translate(),id=rec.id+'_2')
    ProtSeq3 = SeqRecord(rec.seq[2:].translate(),id=rec.id+'_3')

    ProtSeq = ProtSeq1 + ProtSeq2 + ProtSeq3
    ProtSeq.id = rec.id
    
    SeqIO.write(ProtSeq, PPHMM_Scan_DIR + '/Query.fasta', 'fasta')
    rec_id_short = rec.id.split('.')[0]
    
    PPHMM_Scan_CUR = f'{rec_id_short}'.join(PPHMM_Scan_OUT.split('ID'))
    hmmscan_cmd = ['hmmscan',
                   '--domtblout',
                   PPHMM_Scan_CUR,
                   PPHMMDB_PATH,
                   PPHMM_Scan_DIR + '/Query.fasta']
    _ = subprocess.Popen(hmmscan_cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    out = _.communicate()
    os.remove(PPHMM_Scan_DIR + '/Query.fasta')
    
    FeatureValue_List = np.zeros(N_PPHMMs)
    ClusterIDs_List = []
    Score_List = []
    
    with open(PPHMM_Scan_CUR, 'r') as fin:
        for line in fin:
            if not line.startswith('#'):
                line = line.split()
                Cluster_ID = int(line[0].split('_')[1])
                Eval = float(line[6])
                Score = float(line[7])
                if Cluster_ID not in ClusterIDs_List and Eval < Eval_Cutoff:
                    ClusterIDs_List.append(Cluster_ID)
                    Score_List.append(Score)
    FeatureValue_List[ClusterIDs_List] = Score_List  
    SignatureTable = np.vstack((SignatureTable,FeatureValue_List))

df_profiles = pd.DataFrame(SignatureTable)
df_peptides_clusters = (
    df_clusters
    .groupby('cluster')
    .agg({'peptide_name': 'unique', 
          'genus_query': 'unique'})
)
df_profiles = (
    df_profiles
    .rename(index=lambda x: GenBankIDs_List[x], 
            columns=lambda x: str(x) + ';' + '_'.join(df_peptides_clusters.iloc[x]['peptide_name']) + ';' + '_'.join(df_peptides_clusters.iloc[x]['genus_query']))
    .reset_index()
    .rename(columns={'index': 'genome_id'})
    .merge(df_clusters[['genome_id', 'genus_subject']], on='genome_id')
    .merge(df_clusters
       .groupby('genome_id')
       .agg({'cluster':'nunique'})
       .reset_index(),
       on='genome_id')
    .rename(columns={'cluster': 'n_clusters'})
    .drop_duplicates()
    .reset_index(drop=True)
)

df_profiles['n_signals'] = (
    df_profiles
    .iloc[:, 
    df_profiles.columns.get_loc('genome_id')+1 : df_profiles.columns.get_loc('genus_subject')]
    .astype('bool')
    .apply('sum', axis=1)
)
df_profiles.insert(1, 'n_signals', df_profiles.pop('n_signals'))
df_profiles.insert(1, 'n_clusters', df_profiles.pop('n_clusters'))
df_profiles.insert(1, 'genus_subject', df_profiles.pop('genus_subject'))
df_profiles.to_csv(profiles_PATH)

N_Viruses = SignatureTable.shape[0]
Signature_Mat = np.zeros((N_Viruses, N_Viruses))
for i in range (N_Viruses):
    for j in range(i, N_Viruses):
        Signature_i = SignatureTable[i]
        Signature_j = SignatureTable[j]
        Signature_Mat[i,j] = np.sum(np.minimum(Signature_i, Signature_j))/np.sum(np.maximum(Signature_i, Signature_j))
        Signature_Mat[j,i] = Signature_Mat[i,j]

Signature_Mat = 1 - Signature_Mat

Signature_Mat_df = pd.DataFrame(Signature_Mat)
Signature_Mat_df = Signature_Mat_df.rename(index=lambda x: GenBankIDs_List[x],
                    columns=lambda x: GenBankIDs_List[x])

GenBank_Taxons_Dict = {}

for rec in sample:
    ID = rec.id
    Taxon = rec.annotations['taxonomy'][-1]
    Sp = rec.annotations['organism']
    Description = Taxon + '_' + Sp
    Description = re.sub(r'[ ()]', '_', Description).replace('__', '_')
    Description = re.sub(r'[_]$', '', Description)
    GenBank_Taxons_Dict[ID] = Description
    
Signature_Mat_df = Signature_Mat_df.rename(index=lambda x: x + '|' + GenBank_Taxons_Dict[x],
                                           columns=lambda x: x + '|' + GenBank_Taxons_Dict[x])
Signature_Mat_df.to_csv(SignatureMatrix_PATH, sep=",")

def get_signature(acc1, acc2):
    def get_name_of_acc(acc):
        return list(filter(
            lambda x: x.startswith(acc), Signature_Mat_df.columns.tolist()
        ))[0]
    name1, name2 = get_name_of_acc(acc1), get_name_of_acc(acc2)
    return Signature_Mat_df[name1][name2]

