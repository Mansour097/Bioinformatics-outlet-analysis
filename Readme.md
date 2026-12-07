\# Bacterial sequences investigation, 100 sequences extracted from multiple food outlets with equal length 3,940 bp.

&#x20;The goal is clustering sequence and identify relationships between sequences using rpoB. 



&#x20;Files :

1- prepare\_data.sh - prepare sequence and label names. 

2- representatives\_k3 - 3 sequences represent each group. 

3- references\_12 - 4 reference for each representative sequence.

4- outgroup - E. coli to root phylogenetic tree.  

5- extract\_orfs - use Biopython  to produce the longest ORFs and translated into protein   

6- selected\_orfs - shows translated sequences into protein. 

7- 3reference\_selection\_notes - the justification for selecting 4 references for each representative sequence and outgroup selection. 

8 - outlet\_analysis. - script R for clustering and statistical analyses. compute distance matrix, JC69, K-means, PCoA, silhouette and comparing food outlets. 

9- rpoB\_16\_aa\_aligned - aligned sequences ( 3 representative, 12 references, 1 outgroup) used for phylogenetic tree construction. 



Dependencies:

&#x20;used with R

1- Biostrings

2- DECIPHER

3- ape

4- cluster



used with Python

1- Biopython



Workflow done in Bash, R, Python 

Bash 

1- Prepare data via bash and label files with food outlet name.

R 

2- Access to FASTA file. 

3- Change sequence format to DNAStringSet object to calculate distance. 

4- Run alignment sequences for length matching 

5- Change sequences to DNAbin to apply JC69 model and calculate genetic distance. (DNAbin the best format to compute genetic distance in JC69, used JC69 model to measure evolutionary difference among sequences and compute distance matrix.)  

6- Compute Coordinates from JC69 distance matrix and extract outlet names then plot samples coloured by food outlet. ( convert distance matrix into coordinates to plot it)  

7- Perform random seed 42 with nstart 25, and select PCoA axes using K-means then check sequence number in each group.( k- means used to divide sequences, random seed used for reproducibility, and nstart used to prevent wrong selection for optimal group)

8-  Calculate silhouette score for 3 k, and the average for k = 2 to 5 then plot results. ( to assess cluster separation and the average value from 2-5, then choose the highest value)   

9- Plot PCoA points marked by inferred sequence group and Check inferred cluster distribution across food outlets.

10- Show proportions across food outlets within each cluster, then extract sequences for each cluster.

11- Merge two axes coordinates with K-means to compute centroid.

12-  Measure two axes distance from its cluster centre and select three closest sequences. ( to minimize repetition represent each cluster in further steps)  

Python 

13-  Read representative sequences and print count and length

14- Analyse sequences to get the longest ORF using genetic code =11( code = 11 most common use with bacteria, longest-stop free used to produce continues without stop condition.)    

15- select longest ORF protein and save protein sequences.( amino acids were checked from any unexpected stop symbols)

Manual 

16-  use BLASTP to identify gene and the bacterial species.

17- select four references from each representative sequence, the reasons for selection saved in (3reference\_selection\_notes). Also select E. coli as outgroup because it shows the same protein features from a distant organism outside the three groups with length 1342 to root the entire dataset.

18 - The 16 rpoB protein sequences, representative sequences, selected references and the E. coli outgroup were merged manually. 

19 - multiple sequences alignment performed in EMBL-EBI Clustal Omega tool. 

20 - The phylogenetic tree was built using Phylogeny.fr (one click) tool based on the aligned rpoB sequences and rooted using \*E. coli\* as the outgroup.

&#x20;        

