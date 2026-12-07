# Title: Analysis of genetic distance and bacterial sequence clustering through food outlet
# Overview: using bacterial sequencing analysis of food outlet to produce PCoA and JC69 distance and K-means

# Step1: install required libraries: 
library(Biostrings) # read DNA sequences from FASTA files
library(DECIPHER) # perform multiple sequences alignments
library(ape) # adjust sequence formula,calculate genetic distance matrix and perform PCoA analysis
library(cluster) # calculate silhouette to choose appropriate cluster number from K-means

#step 2: Read FASTA files

# store FASTA files
fas_files <- list.files(path = "data", pattern = "\\.fasta$", full.names = TRUE)

# Convert unaligned sequences into DNAStringSet
seqs_unlin <- readDNAStringSet(fas_files)

#Step3: Run multiple sequence alignment to match length
alinged_seqs <- AlignSeqs(raw_seqs)

# check for equal length for all aligned sequences 
unique(width(alinged_seqs))

#Convert aligned sequences to DNAbin matrix 
alinged_bin <- as.DNAbin(alinged_seqs)

#Step4: Calculate JC69 distance genetics matrix 
# Compute genetic distances by JC69 model
jc69_dist <- dist.dna(alinged_bin, model = "JC69")

#check summary of distance matrix 
summary(as.vector(jc69_dist))

# Step5: Perform PCoA analysis  

#Compute Coordinates from JC69 distance matrix 
pcoa_res <- pcoa(jc69_dist)

# display first rows of the first two PCoA axes
head(pcoa_res$vectors[, 1:2])

# Step6: plot PCoA results coloured by food outlet

# extract outlet names from sequences names 
outlets <- factor(sub("^seq[0-9]+_", "", rownames(pcoa_res$vectors)))

# Draw plot samples coloured by food outlet 
plot(pcoa_res$vectors[, 1], pcoa_res$vectors[, 2],
     col = outlets,
     pch = 19,
     xlab = "PCoA Axis 1",
     ylab = "PCoA Axis 2",
     main = "PCoA coloured by Food Outlet")

# Show a legend for each food outlet

legend("topleft",
       title = "Food_outlet",
       legend = levels(outlets),
       col = seq_along(levels(outlets)),
       pch = 19,
       cex = 0.85)
# step7 : perform K-means clustering on PCoA coordinates

# set random seed for reproducible k-means results 
set.seed(42)

# select PCoA axes and divide axes using K-means 

pcoa_coords <- pcoa_res$vectors[, 1:2]
km_num <- kmeans(pcoa_coords, centers = 3, nstart = 25)

# check samples number in each cluster

table(km_num$cluster)

#Step 8: check silhouette score for three cluster 

sil_K3 <- silhouette(km_num$cluster, dist(pcoa_coords))
summary(sil_K3)$avg.width

# Calculate average silhouette rates for k = 2 to 5
k_range <- 2:5
avg_sil <- sapply(k_range, function(k) {
  set.seed(42)
  km_temp <- kmeans(pcoa_coords, centers = k, nstart = 25)
  summary(silhouette(km_temp$cluster, dist(pcoa_coords)))$avg.width
})

# Plot silhouette score across different K values to choose optimal K
plot(k_range, avg_sil,
     type = "b",
     pch = 19,
     xaxt = "n",
     xlab = "Number of Clusters (k)",
     ylab = "Mean Silhouette Score",
     main = "Silhouette Score Comparison for k = 2 to 5")
axis(1, at = k_range)

#Step9 :
# Plot PCoA coloured by inferred sequence group 
plot(pcoa_coords[, 1], pcoa_coords[, 2],
     col = km_num$cluster,
     pch = 19,
     xlab = "PCoA Axis 1",
     ylab = "PCoA Axis 2",
     main = "PCoA Coloured by inferred sequence group")

# Add legend for clusters
legend("topright",
       title = "Sequence Group",
       legend = sort(unique(km_num$cluster)),
       col = sort(unique(km_num$cluster)),
       pch = 19,
       cex = 0.85)

#step 10 : Check inferred cluster  distribution across food outlets
tab_outlet <- table(km_num$cluster, outlets)
tab_outlet

# Show proportions across outlets within each cluster
round(prop.table(tab_outlet, 1), 2)

####################################################

# Extract all members for each cluster (k = 3)

for (k in sort(unique(km_num$cluster))) {
  cat("\n=== Cluster", k, "===\n")
  print(names(km_num$cluster[km_num$cluster == k]))
}

# Merge PCoA coordinates and k-means cluster 
pcoa_df <- data.frame(
  seq_id  = rownames(pcoa_coords),
  axis1   = pcoa_coords[, 1],
  axis2   = pcoa_coords[, 2],
  grp     = km_num$cluster,
  stringsAsFactors = FALSE
)

# Compute the centroid for each cluster
grp_centers <- aggregate(cbind(axis1, axis2) ~ grp, data = pcoa_df, FUN = mean)

# Measure each sequence site distance from its cluster center in PCoA
merged_df <- merge(pcoa_df, grp_centers, by = "grp", suffixes = c("", "_cen"))
merged_df$cen_dist <- sqrt(
  (merged_df$axis1 - merged_df$axis1_cen)^2 +
    (merged_df$axis2 - merged_df$axis2_cen)^2
)

# display the closest sequences to each cluster centroid
for (g in sort(unique(merged_df$grp))) {
  grp_sub <- merged_df[merged_df$grp == g, ]
  grp_sub <- grp_sub[order(grp_sub$cen_dist), ]
  cat(sprintf("\n--- Closest to centroid: Cluster %d ---\n", g))
  print(head(grp_sub[, c("seq_id", "cen_dist")], 3), row.names = FALSE)
}