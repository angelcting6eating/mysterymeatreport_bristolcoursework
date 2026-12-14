# Mystery Meat Report- Bioinformatics pipeline 
### Bioinformatics pipeline analysis and report for the module Introduction to Bioinformatics at the University of Bristol, MSc Bioinformatics.
This repository contains a reproducible bioinformatics analysis pipeline for an imaginary foodborne bacterial outbreak in Bristol, in which 100 unidentified bacterial protein-coding DNA sequences were collected from eight fictional food outlets. Sequences analysed in this pipeline have been trimmed and organised in a FASTA file directory prior to analysis. 
In this pipeline, Sequences in the pipeline were analysed using multiple sequence alignment, Jukes–Cantor-corrected genetic distances, principal coordinates analysis (PCoA), Silhouette analysis, k-means clustering, open reading frame prediction, BLASTP and phylogenetic reconstruction. 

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
 - data/raw/          Original input sequences
 - data/processed/    Intermediate, processed and final sequence files
 - data/references/   Reference proteins for each cluster and outgroup
 - data/blast/: Protein BLAST results of each cluster using the NCBI non-redundant protein sequences (nr) database, likely identity of each reference 
 - scripts/: Bash, R and Python scripts for DNA preperation, sequence alignemnet, phylogenetic tree construction, clustering, open reading frame(ORF) prediction
 - figures/:  Figures generated from the analysis:Comparison of Raw and JC69 Distances.png, K-means Clustering of Bacterial DNA Sequences.png, NJ_vs_MLtree.png,PCoA 3 and 4 of, Bacterial DNA Sequences.png, PCoA1 and 2 of Bacterial DNA Sequences.png,alignedbacteria_visualisation.png, bootstrappedMLtree.png, phylogenetic_tree_estimate.png, rootedMLtree.png, rooted_NJtree.png, silhouette_choose_no.clusters.pn


Software used and its Dependencies
- Bash:FASTA file preparation and sequence-header modification
- MUSCLE:DNA and protein multiple sequence alignment
- R:	Genetic distances, PCoA, clustering and phylogenetics, 	Silhouette analysis, ape:Sequence distance calculations and NJ tree reconstruction, ggplot2:	PCoA visualisation, phangorn:	ML phylogenetics and bootstrap analysis,  phytools:	NJ–ML phylogenetic tree comparison, treesurgeon:	Tree rooting and clade-support annotation
- Python:ORF prediction and protein translation; Biopython for FASTA processing, reverse complements and translation
NCBI: BLASTP	Protein identification and reference sequence selection


Installing R packages:
install.packages(c(
  "ape",
  "ggplot2",
  "cluster",
  "phangorn",
  "phytools"
))
The treesurgeon package was installed from GitHub:
install.packages("remotes")
remotes::install_github("evo-palaeo/treesurgeon")

Pyhton dependencies:
python3 -m pip install biopython


Analysis workflow:
1) Data preparation with BASH
2) DNA sequence alignment on Phylogeny.fr
3) Genetic distance analysis and PCoA using R
4) K-means clustering and silhouette analysis
5) Representative sequence selection
6) ORF prediction and translation using Python
7) Protein identification using BLASTP
8) Protein alignment
9) Neighbour-joining phylogeny
10) Maximum-likelihood phylogeny
11) Bootstrap analysis and tree comparison

Reproducing the pipeline:
- 1)Data preparation with BASH.
Raw dataset: 100 DNA sequences distributed across eight food outlet directories.
Bash was used to combine the sequences into a single FASTA file. 
Sequence headers were modified to preserve each sequence's outlet of origin.
Output: data/processed/combined.fasta

- 2)DNA sequence alignment.
All 100 DNA sequences were aligned using MUSCLE through Phylogeny.fr.
link:https://phylogeny.fr/tools/muscle 
Single-step MUSCLE, which allows the alignment of all 100 sequences instead of “A la carte” mode, was used due to “A la carte”’s 50-sequence limit. Single-step MUSCLE, which allows the alignment of all 100 sequences instead of “A la carte” mode, was used due to “A la carte”’s 50-sequence limit. The resulting alignment was kept without  trimming. In later genetic distance calculations, pairwise deletion was used to account for gap-containing positions.
Manual step(non-code): Upload the combined FASTA file to MUSCLE, download the aligned sequences and save them to the processed-data directory.
Output: data/processed/aligned_sequences.aln
Rationale: Keeping the full alignment allows sequence information to be preserved. However, gap-rich and potentially poorly aligned regions could affect distance estimates.

- 3)Genetic distance analysis and PCoA using R.
Using ape package to calculate Pairwise nucleotide distances.
Both raw genetic distances and Jukes–Cantor (JC69)-corrected distances were examined. Graphs found in figures called "Comparison of Raw and JC69 Distance" could be found for said comparison.
JC69 was used to account for the possibility of multiple nucleotide substitutions occurring at the same position.
Principal coordinates analysis (PCoA) was performed on the corrected distance matrix using cmdscale().
The first four PCoA axes accounted for approximately 94.56% of the sum of positive eigenvalues.
PCoA results were visualised with sequences coloured by Food outlet and	inferred k-means sequence group.
Script: scripts/clustering.Rmd
Rationale: PCoA enabled genetic similarity patterns to be visualised, while the corrected distance matrix provided the basis for subsequent clustering.

- 4)K-means clustering and silhouette analysis.
K-means clustering was performed on the first ten PCoA coordinates. Candidate values of k from 2 to 10 were evaluated using mean silhouette width. This could be found in "/figures/silhouette_choose_no.clusters.png".
The highest mean silhouette width occurred at k = 5, approximately 0.82. Five sequence groups were therefore chosen.
Cluster sizes were: 17 sequences for cluster 1, 22 sequences for cluster 2, 22 sequences for cluster 3, 22 sequences for cluster 4,17 sequences for cluster 5. There is a total of	100 sequences.
Rationale: Silhouette analysis acts as quantitative support for the number of groups rather than relying on visual inspection of the PCoA plots.
However, K-means groups are only computationally inferred genetic clusters. They do not automatically equate to distinct species.

- 5)Selecting representative sequences.
One representative sequence was selected from each cluster using a medoid-based approach.
JC69-corrected distances between sequences within each cluster were extracted. The distances of each sequence to all the members of the same cluster were calculated. The sequence with the smallest total distance was then selected.
Rationale: Medoids choose an observed sequence that is genetically central to its assigned group, avoiding arbitrary representative selection. A centroid was not chosen as it may not be an actual organism. A random sequence within a cluster was not use as the sequence may be an outlier.
The five selected representatives were:	outlet_01_seq068 for cluster 1,	outlet_08_seq092 for cluster 2,	outlet_05_seq074 for cluster 3,	outlet_05_seq033 for cluster 4,	outlet_02_seq053 for cluster 5
Output: data/processed/representatives.fasta

- 6)ORF prediction and protein translation in Python.
The five representative DNA sequences were analysed using Python and Biopython.
The process was the following:
   -	Generating reverse-complement sequences
   -	Translating all six reading frames using bacterial genetic code table 11
   -	Excluding incomplete codons
   -	Splitting translated sequences at stop codons
   -	Selecting the longest uninterrupted amino acid fragment
Script: scripts/orf_prediction.py
Output: data/processed/translated_proteins.fasta
Rationale: Examining six reading frames allowed protein-coding fragments to be detected regardless of coding orientation.
However, selecting the longest stop-free fragment does not necessarily equate to a complete biological ORF as the nitiation codons were not explicitly validated.

- 7)Reference group BLASTP identification and reference selection.
The five predicted proteins were searched using NCBI BLASTP.
Matches were evaluated based on	protein annotation, percentage sequence identity, query coverage, E-value and taxonomic information.
BLAST database: non-redundant protein sequences (nr) database (accessed 30th November 2026)
link:https://blast.ncbi.nlm.nih.gov/Blast.cgi?PROGRAM=blastp&PAGE_TYPE=BlastSearch&LINK_LOC=blasthome.
All five representatives were identified as: homologues of DNA-directed RNA polymerase beta subunit (RpoB).
Likely candidate identity of each cluster:	Staphylococcus aureus	(cluster 1), Lactiplantibacillus sp.	(cluster 2),	Brachybacterium sp.(cluster 3),	Micrococcus luteus	(cluster 4), Bifidobacterium longum	(cluster 5)
All matches had full query coverage and an E-values of zero.
Four homologous RpoB reference sequences were then selected for each cluster.
Reference selection rationale: This was chosen to provide taxonomic breadth. References included closely related and more distantly related bacteria. All the references were homologous RpoB protein sequences.

- 8)Selecting an outgroup.
A cyanobacterial RpoB sequence from Microcoleus anatoxicus was selected as the outgroup.
Reported accession: XHM24770.1 
The outgroup was selected because Cyanobacteria represent a bacterial lineage outside the principal ingroup lineages, Bacillota and Actinomycetota. A homologous protein was required to ensure that the outgroup could be aligned meaningfully with the ingroup sequences during phylogenetic tree reconstruction. The taxonomic rationale was informed by the bacterial tree of life described by Hug et al. (2016).

- 9)Protein alignment.
The predicted proteins, 20 selected reference sequences and the outgroup were combined into a single FASTA dataset and were aligned using MUSCLE.
Input: data/processed/all_rpob_sequences.fasta
Output: data/processed/rpob_aligned_seq.fasta
Manual step: all_rpob_sequences.fasta was uploaded, and the alignment algorithm PPP was used on phylogeny.fr

- 10)Neighbour-joining phylogeny.
The aligned protein FASTA was imported into R using ape::read.FASTA().
Pairwise amino acid distances were calculated.
A neighbour-joining phylogenetic tree was reconstructed using:
nj_tree <- nj(aa_dist)
The tree was rooted using the Microcoleus anatoxicus outgroup.
Full script available at phylogeny.rmd
Rationale: NJ provided a distance-based estimate of relationships against which the ML phylogeny could be compared.

- 11)Maximum-likelihood phylogeny.
Maximum-likelihood reconstruction was performed using the phangorn package.
The NJ tree was used as the initial topology, and likelihood estimation was performed under the WAG amino acid substitution model.
The resulting tree was rooted using the same outgroup.
Rationale: ML evaluates amino acid substitutions using an explicit evolutionary model rather than relying solely on pairwise observed differences.
Full script available at phylogeny.rmd

- 12)Bootstrap analysis and tree comparison.
The ML tree was evaluated using 100 non-parametric bootstrap replicates.
Bootstrap-derived clade support was mapped onto the rooted ML tree.
The NJ and ML trees were subsequently compared using phytools::cophylo().
Rationale: Bootstrap analysis assessed the stability of inferred clades under alignment resampling, while the NJ–ML comparison allowed relationships inferred by different reconstruction approaches to be assessed.
Script: scripts/phylogeny.Rmd


5. Reproducing the Analysis
Clone the repository:
git clone https://github.com/angelcting6eating/mysterymeatreport_bristolcoursework.git
cd mysterymeatreport_bristolcoursework


6. Summary of Results: 
Five genetically distinct bacterial sequence groups were identified.
Cluster 1, represented by an RpoB sequence closely matching Staphylococcus aureus, was detected exclusively in food outlets 01 and 02.
Cluster one represented 60.0% and 53.3% of the sampled sequences from outlets 01 and 02, respectively. The other clusters were more widely distributed across the eight outlets.
The ML phylogenetic tree placed all five representative proteins alongside taxonomically consistent reference sequences.
Bootstrap support for the closest representative–reference pairings ranged from 72% to 100%. Deeper evolutionary relationships received weaker support.
Staphylococcus aureus has the leading potential foodborne pathogen among the bacteria investigated. However, the analysis cannot establish enterotoxin production or conclude a definitive outbreak source.

7. Limitations of the paper
-PCoA reduces the genetic relationship of sequences into a few dimensions and reduces its variation(Figure 1 and 2)(Gower, 1966). This causes the overlapping of clusters 3 and 4 seen in Figure 2.
Additionally, K-means grouping assumes clusters to be compact and may not directly correspond to bacterial species, ignoring diversity within groups (Chen,2025). 
In ORF prediction, the longest stop-free fragment may not be a complete ORF, as start and stop codons were not validated. An untrimmed alignment may lead to poorly aligned regions influencing distances, which affects pairwise deletion as it compares pairs over different numbers of sites. 
In the reconstruction of phylogenetic trees, the ML nodes had a bootstrap support of 0 and 0.57 in deeper nodes(Figure 3), showing instability. The discrepancies between NJ and ML with the Bacillus cereus group further enhance that unreliability. One of the causes of this might be due to Bacillus strains sharing RpoB nucleotide polymorphisms (EFSA Panel,2019).  Both trees also do not independently validate evolutionary history, as both trees used the same alignment. The WAG model was also not compared against other substitution models. Additionally, 100 bootstrap replicates are a low estimate. A larger number of replicates (e.g 1000) could provide a more accurate estimate.

8. Future Directions
Future investigation should test for staphylococcal enterotoxin genes in foods and use whole-genome sequencing to determine whether outlets 1 and 2 share the same strain(Fisher,2018). Hierarchical clustering and analysing multiple sequences per cluster could improve accuracy in k-means. In terms of phylogenetic trees, increased bootstrap replicates, outgroups and additional references would improve bioinformatics conclusions





