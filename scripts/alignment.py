#!/usr/bin/env python
# coding: utf-8

from Bio import SeqIO
import subprocess
import os
import shutil

clusters_file_PATH = 'results/ClustersBitscore.txt'
extracted_peptides_PATH = 'results/jackhmmer/ExtractedPeptides_jackhmmer.fasta'
clustalo_out_PATH = 'results/clustalo_out.txt'

Alignments_DIR = 'results/alignments/'

if Alignments_DIR.split('results/')[1].strip('/') in os.listdir('results'):
    shutil.rmtree(Alignments_DIR)
os.makedirs(Alignments_DIR)

Cluster_FILE = 'results/Cluster.fasta'

clustalo_cmd = [
    'clustalo',
    '-i', Cluster_FILE,
    '-o', Alignments_DIR+'Cluster_aln.fasta',
    '--force'
]

clustalo_cmd = ['clustalo',
                '-i', Cluster_FILE,
                '-o', Alignments_DIR + 'Cluster_aln.fasta', 
                '--force']

sequences = {_.name: _ for _ in SeqIO.parse(extracted_peptides_PATH, 'fasta')}

with open(clusters_file_PATH, 'r') as clustersf:
    clusters_dict = dict()
    for i, line in enumerate(clustersf):
        cluster = []
        ids = line.split('\t')
        for _id in ids:
            cluster.append(sequences[_id.strip()])
        clusters_dict[f'Cluster_{i}'] = cluster 

total = len(clusters_dict)

for i, cluster_n in enumerate(clusters_dict.keys()):
    print(f'{i+1}/{total}', end='\r')
    clusters_dict_value = clusters_dict[cluster_n]
    
    if len(clusters_dict_value) == 1:
        SeqIO.write(clusters_dict_value, Alignments_DIR + cluster_n + '_aln.fasta', 'fasta')
    
    else:
        SeqIO.write(clusters_dict_value, Cluster_FILE, 'fasta')
        clustalo_cmd[4] = Alignments_DIR + cluster_n + '_aln.fasta'
        _ = subprocess.Popen(clustalo_cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        out = _.communicate()

