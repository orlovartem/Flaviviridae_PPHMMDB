# Flaviviridae Mature Protein Profiling Pipeline

A comprehensive pipeline for processing flavivirus genomic data, extracting mature proteins, clustering sequences, building alignments, and creating HMM profiles.

## Usage
<pre>
./run.sh
</pre>

## Pipeline Stages

### 1. data.py - RefSeq Data Loading
**Description:** Loading RefSeq records

**Input:**
- `data/VMR_MSL39.v2_20240920.xlsx` - ICTV VMR data

**Output:**
- `results/flavi_refseq.gb` - Reference annotated genomes
- `results/refseq_species.csv` - Table of virus genera and species

---

### 2. extraction.py - Mature Protein Extraction
**Description:** Extraction of mature proteins

**Input:**
- `results/flavi_refseq.gb` - Reference annotated genomes
- `results/refseq_species.csv` - Table of virus genera and species
- `data/flavi_all.gb` - Sample of non-annotated genome sequences
- `data/extraction_config.json` - Configuration file for mature protein extraction

**Output:**
- `results/sample_info.csv` - Genera and species of the sample
- `results/refseq_peptides.csv` - Mature reference proteins
- `results/jackhmmer/ExtractedPeptides_jackhmmer.fasta` - Sequences extracted by jackhmmer findings
- `results/jackhmmer/jackhmmer_*` - Jackhmmer output
- `results/MaturePeptides.fasta` - Mature reference protein sequences
- `results/flavi_cds.fasta` - Coding sequences of non-annotated genomes
- `results/flavi_cds_1500nt.fasta` - Coding sequences filtered by length >1500 nt
- `results/jackhmmer/subject_peptides_pivot_jackhmmer.csv` - Representation of findings in coding regions of sample genomes
- `results/refseq_peptides_pivot.csv` - Summary table of protein lengths and representation in reference genomes

---

### 3. clustering.py - MCL Clustering
**Description:** MCL clustering

**Input:**
- `results/sample_info.csv` - Genera and species of the sample
- `results/refseq_peptides.csv` - Mature reference proteins
- `results/jackhmmer/ExtractedPeptides_jackhmmer.fasta` - Sequences extracted by jackhmmer findings

**Output:**
- `results/ClustersBitscore.txt` - MCL clusters
- `results/BitScoreMat.tsv` - Pairwise bitscore matrix (blastp)
- `results/df_clusters.csv` - Table with extracted protein information
- `results/sample_peptides.csv` - Representation of extracted proteins in sample genomes
- `clusters_info.csv` - Count of extracted proteins by genus

---

### 4. alignment.py - ClustalO Alignment
**Description:** ClustalO alignment

**Input:**
- `results/jackhmmer/ExtractedPeptides_jackhmmer.fasta` - Sequences extracted by jackhmmer findings
- `results/ClustersBitscore.txt` - MCL clusters

**Output:**
- `results/alignments/Cluster_*_aln.fasta` - Cluster sequence alignments

---

### 5. profiles.py - Profile Building
**Description:** Building profiles

**Input:**
- `results/alignments/Cluster_*_aln.fasta` - Cluster sequence alignments
- `data/flavi_all.gb` - Sample of non-annotated genome sequences

**Output:**
- `results/PPHMMs/*.hmm` - HMM profiles
- `results/PPHMMDB/*` - HMM profile database
- `results/PPHMM_Scan/*.txt` - hmmscan output for signature generation
- `results/profiles_signals.csv` - Table of cluster profile signals across sample genomes
- `results/signature_mat.csv` - Signature matrix

---

## Scheme
<pre>
data.py
↓
extraction.py 
↓
clustering.py
↓
alignment.py
↓
profiles.py
</pre>

## Directory Structure
<pre>
.
├── data/
│ ├── extraction_config.json
│ ├── flavi_all.gb
│ └── VMR_MSL39.v2_20240920.xlsx
├── results/
│ ├── alignments/
│ ├── jackhmmer/
│ ├── PPHMM_Scan/
│ ├── PPHMMDB/
│ ├── PPHMMs/
│ ├── BitScoreMat.tsv
│ ├── clusters_info.csv
│ ├── ClustersBitscore.txt
│ ├── custom_peptides.gb
│ ├── df_clusters.csv
│ ├── flavi_cds_1500nt.fasta
│ ├── flavi_cds.fasta
│ ├── flavi_refseq.gb
│ ├── MaturePeptides.fasta
│ ├── profiles_signals.csv
│ ├── refseq_peptides_pivot.csv
│ ├── refseq_peptides.csv
│ ├── refseq_species.csv
│ ├── sample_info.csv
│ ├── sample_peptides.csv
│ └── signature_mat.csv
└── scripts/
  ├── data.py
  ├── extraction.py
  ├── alignment.py
  ├── clustering.py
  └── profiles.py
</pre>
## Requirements

- Python 3.12.2
- Required packages: Biopython 1.86, pandas 2.2.3, numpy 2.1.3
- External tools:
  - [HMMER](http://hmmer.org/) - 3.4
  - [BLAST+](https://blast.ncbi.nlm.nih.gov/Blast.cgi?PAGE_TYPE=BlastDocs&DOC_TYPE=Download) - 2.16.0+
  - [MCL](https://micans.org/mcl/) - release 22-282
  - [ClustalO](http://www.clustal.org/omega/) - 1.2.4

