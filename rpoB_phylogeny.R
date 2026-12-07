### Required packages 
library(Biostrings)
library(phangorn)
library(ape)


# Inspect alignment data and check length
aling_aa <- readAAStringSet("rpoB_16_aa_aligned.fasta")
length(aling_aa)

# Change data to AAbin then phyDat for applying model
alin_abin <- as.AAbin(aling_aa)
aling_phy <- phyDat(alin_abin, type = "AA")

# Compute protein distance by LG model 
aling_matrix <- dist.ml(aling_phy, model = "LG")

# Building tree
nj_tree <- nj(aling_matrix)

# Check tip label
nj_tree$tip.label

# Root outgroup with E. coli
ecoli_idx <- which(
  nj_tree$tip.label == "CAK1353407.1 DNA-directed RNA polymerase subunit beta [Escherichia coli]"
)
ecoli_rooted_tree <- root(nj_tree, outgroup = ecoli_idx, resolve.root = TRUE)

# Clean tip labels for clarity 
clean_labels <- ecoli_rooted_tree$tip.label
clean_labels <- sub(" DNA-directed RNA polymerase subunit beta", "", clean_labels)
clean_labels <- sub("MULTISPECIES: ", "", clean_labels)
clean_labels <- sub(" strand=.*", "", clean_labels)
ecoli_rooted_tree$tip.label <- clean_labels

# Tree plot
plot(ecoli_rooted_tree, cex = 0.85, no.margin = TRUE)

