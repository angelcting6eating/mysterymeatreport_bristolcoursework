# mysterymeatreport_bristolcoursework
Bristol Bacteria Meat Mystery Coursework-Coursework for Introduction to Bioinformatics (University of Bristol, MSc Bioinformatics).
This repository contains a reproducible bioinformatics analysis pipeline of an imaginary foodborne bacterial outbreak in Bristol, where 100 unidentified bacterial protein-coding DNA sequences were collected from eight fictional food outlets. Sequences analysed in this pipeline have been trimmed and organised in a FASTA file directory. Sequences in the pipeline were analysed using multiple sequence alignment, Jukes–Cantor-corrected genetic distances, principal coordinates analysis (PCoA), Silhouette analysis, k-means clustering, open reading frame prediction, BLASTP and phylogenetic reconstruction. 

Aim:
To identify bacterial sequence groups and their taxa, examine the distributions of bacteria within each outlet, and deduce a likely pathogen and implicated outlets with phylogenetic evidence. However, it is important to note that the detection of bacterial DNA does not directly imply pathogenicity or confirm that contaminated food caused the illness.
The following questions will be answered:
-What protein is encoded by the sequences?
- Which bacterial taxa are represented by the different sequence groups?
- How does the available sequence and phylogenetic evidence support your interpretation of the likely pathogen and the outlets potentially implicated?
- How many distinct bacterial sequence groups are represented in the samples, and at which outlets is each group found?

Dataset:
100 previously trimmed DNA sequences organised into eight food outlet directories. Sequences were supplied in FASTA format and were initially unannotated. The raw files can be found in data/raw/. All the FASTA files are organised by outlets.


Repository structure:
 data/raw/          Original input sequences
 data/processed/    Intermediate, processed and final sequence files
 data/references/   Reference proteins for each cluster and outgroup
 data/blast/: Protein BLAST results of each cluster using the NCBI non-redundant protein sequences (nr) database, likely identity of each reference 
 
 scripts/: Bash, R and Python scripts for DNA preperation, sequence alignemnet, phylogenetic tree construction, clustering, open reading frame(ORF) prediction
 
 figures/:  Figures generated from the analysis:Comparison of Raw and JC69 Distances.png, K-means Clustering of Bacterial DNA Sequences.png, NJ_vs_MLtree.png,PCoA 3 and 4 of, Bacterial DNA Sequences.png, PCoA1 and 2 of Bacterial DNA Sequences.png,alignedbacteria_visualisation.png, bootstrappedMLtree.png, phylogenetic_tree_estimate.png, rootedMLtree.png, rooted_NJtree.png, silhouette_choose_no.clusters.pn


Software used and its Dependencies
Bash:FASTA file preparation and sequence-header modification
MUSCLE:DNA and protein multiple sequence alignment
R:	Genetic distances, PCoA, clustering and phylogenetics
ape:Sequence distance calculations and NJ tree reconstruction
ggplot2:	PCoA visualisation
cluster:	Silhouette analysis
phangorn:	ML phylogenetics and bootstrap analysis
phytools:	NJ–ML phylogenetic tree comparison
treesurgeon:	Tree rooting and clade-support annotation
Python:ORF prediction and protein translation; Biopython for FASTA processing, reverse complements and translation
NCBI: BLASTP	Protein identification and reference sequence selection
