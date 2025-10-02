# Load necessary libraries
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}
#BiocManager::install("GO.db")
#BiocManager::install("impute")
#install.packages("WGCNA")
library(WGCNA)
#install.packages("readr")
library(readr)
#install.packages("dplyr")
library(dplyr)
#install.packages("ggplot2")
library(ggplot2)
library(GO.db)
#install.packages("WGCNA", dependencies = TRUE)
#install.packages("pheatmap")

# Load library
library("pheatmap")
#install.packages("igraph")
library(igraph)

library(ggraph)
library(tidygraph)


# Set working directory
setwd("C:/Users/Annitso/Desktop/BIOINFO/Διπλωματική Εργασία/Μελέτη Ηπείρου/Metabolomics")

# Load the dataset
data_full <- read_delim("combined_file.csv", delim = ";")

# Subset columns 35 to 284 for WGCNA
data <- data_full[, 35:284]

# Ensure data is numeric
data <- as.data.frame(lapply(data, as.numeric))

# Check for good metabolites and samples
gsg <- goodSamplesGenes(data, verbose = 3)
if (!gsg$allOK) {
  data <- data[gsg$goodSamples, gsg$goodGenes]
}


# Choose the soft-thresholding power
powers <- c(1:20) # Test a range of powers
sft <- pickSoftThreshold(data, powerVector = powers, verbose = 5)

# Plot Scale-Free Topology Fit
png("WGCNA_scale_free_topology_fit.png", width = 1200, height = 800)
plot(sft$fitIndices[,1], -sign(sft$fitIndices[,3]) * sft$fitIndices[,2], type="o",
     xlab="Soft Threshold (Power)", ylab="Scale Free Topology Model Fit", main="Soft Thresholding Power Selection")
abline(h=0.9, col="red")  # We typically choose the lowest power where R² > 0.9
dev.off()

# Select optimal power (modify as needed based on plot inspection)
selected_power <- 4  # Adjust based on scale-free topology fit

# Fix potential namespace conflict for cor()
temp_cor <- cor
cor <- WGCNA::cor

# Enable multithreading (optional but helpful)
enableWGCNAThreads()

# Run blockwiseModules and keep TOM in memory
netwk <- blockwiseModules(
  data, 
  power = selected_power,
  networkType = "signed",
  deepSplit = 2,
  pamRespectsDendro = FALSE,
  minModuleSize = 5,
  maxBlockSize = 4000,
  reassignThreshold = 0,
  mergeCutHeight = 0.25,
  saveTOMs = FALSE,            # Do NOT save to disk
  saveTOMFileBase = NULL,      # Not needed when not saving
  numericLabels = TRUE,
  verbose = 3
)

# Calculate TOM manually using adjacency
adjacency <- adjacency(data, power = selected_power, type = "signed")
TOM <- TOMsimilarity(adjacency)
TOM_matrix <- as.matrix(TOM)
# Assign metabolite names to TOM matrix
gene_names <- colnames(data)
colnames(TOM_matrix) <- rownames(TOM_matrix) <- gene_names
colnames(TOM) <- rownames(TOM) <- gene_names

# Convert TOM matrix to long-format edge list
tom_df <- as.data.frame(as.table(TOM))
colnames(tom_df) <- c("Gene1", "Gene2", "Correlation")

# Remove self-loops
tom_df <- tom_df[tom_df$Gene1 != tom_df$Gene2, ]
tom_df <- tom_df %>% arrange(desc(abs(Correlation)))
# Save to CSV
write.csv(tom_df, "WGCNA_metabolite_network_edges.csv", row.names = FALSE)

nPerm <- 10
TOM_stat_perm <- numeric(nPerm)

# Observed statistic
TOM_obs <- TOM
TOM_stat_obs <- mean(TOM_obs[upper.tri(TOM_obs)])

set.seed(123)
for (i in 1:nPerm) {
  data_perm <- data
  for (j in 1:ncol(data_perm)) {
    data_perm[, j] <- sample(data_perm[, j])
  }
  
  # Compute adjacency and TOM
  adj_perm <- adjacency(data_perm, power = selected_power, type = "signed")
  TOM_perm <- TOMsimilarity(adj_perm)
  
  # Calculate same statistic
  TOM_stat_perm[i] <- mean(TOM_perm[upper.tri(TOM_perm)])
}

# Compute p-value
p_value <- mean(TOM_stat_perm >= TOM_stat_obs)

cat("Observed mean TOM:", TOM_stat_obs, "\n")
cat("Permutation test p-value:", p_value, "\n")


# Flatten the TOM into a long data frame and get top edges
TOM_melt <- as.data.frame(as.table(TOM_matrix))
TOM_melt <- TOM_melt[TOM_melt$Freq > 0 & TOM_melt$Var1 != TOM_melt$Var2, ]
TOM_melt <- TOM_melt[order(-TOM_melt$Freq), ]

# Keep top N strongest edges to simplify the graph
topEdges <- head(TOM_melt, 1000)

# Create an igraph graph object and remove duplicate edges
network <- graph_from_data_frame(topEdges, directed = FALSE)
network <- simplify(network, remove.multiple = TRUE, remove.loops = TRUE)

# Calculate node degrees (connectivity)
node_degrees <- degree(network, mode = "all")

# Calculate mean connectivity (mean degree)
mean_connectivity <- mean(node_degrees)

# Print the results
cat("Mean connectivity (average node degree):", mean_connectivity, "\n")


# Convert module labels to colors
moduleColors <- labels2colors(netwk$colors)

# Assign node colors based on module colors
V(network)$color <- moduleColors[match(V(network)$name, colnames(data))]

# Compute node degrees (connectivity)
node_degrees <- degree(network, mode = "all")

# Scale node sizes: larger nodes for highly connected metabolites
V(network)$size <- 5 + (node_degrees / max(node_degrees)) * 10  # Min size 5, max 15

# Assign metabolite names as labels
V(network)$label <- V(network)$name  

# Layout for filtered network
layout2 <- layout_with_fr(network)

# Enhanced plot 2: Filtered network (only strong correlations), labeled with metabolite names
png("WGCNA_Network_Visualisation.png", width = 4000, height = 3000)
plot(network, 
     layout = layout2,
     vertex.size = V(network)$size,              
     vertex.color = V(network)$color,
     vertex.label = V(network)$label,
     vertex.label.cex = 0.7,                
     vertex.label.color = "black",          # Black labels
     vertex.label.font = 2,                 # Bold labels
     edge.width = topEdges$Correlation * 5,  
     edge.color = "grey80",                 # Light grey edges
     main = "Filtered Metabolite Network (Top 1000 edges)")
dev.off()


# Convert igraph network to tidygraph object
network_tidy <- as_tbl_graph(network)

# Add module colors and degree as node attributes
network_tidy <- network_tidy %>%
  mutate(
    ModuleColor = moduleColors[match(name, colnames(data))],
    Degree = centrality_degree(mode = "all")  # compute degree
  )

# Create and save the network visualization
png("WGCNA_network_ggraph.png", width = 5000, height = 4000, res = 300)

ggraph(network_tidy, layout = "fr") +
  geom_edge_link(alpha = 0.1, color = "grey70") +
  geom_node_point(aes(color = ModuleColor, size = Degree)) +
  geom_node_text(aes(label = name), repel = TRUE, size = 2.5, color = "black") +  # node labels
  scale_color_identity() +  # use WGCNA colors directly
  scale_size(range = c(3, 12)) +  # adjust size range
  theme_void() +
  labs(title = "WGCNA Metabolite Co-Expression Network\n(Colored by Module, Size by Degree)")

dev.off()


### DISEASES HEATMAP ###
# Extract traits (s2m and s2sya) from your full dataset
traitData <- data_full[, c("s2m", "s2sya")]
# Ensure trait data row order matches expression data
traitData <- traitData[rownames(data), ]


MEs <- moduleEigengenes(data, colors = moduleColors)$eigengenes

# Optionally rename MEs for clarity
MEs <- orderMEs(MEs)

# Calculate correlations
moduleTraitCor <- cor(MEs, traitData, use = "p")
moduleTraitPvalue <- corPvalueStudent(moduleTraitCor, nrow(data))  # n = number of samples

# Apply BH FDR correction across all p-values
moduleTraitFDR <- matrix(p.adjust(as.vector(moduleTraitPvalue), method = "BH"),
                         nrow = nrow(moduleTraitPvalue),
                         ncol = ncol(moduleTraitPvalue))
rownames(moduleTraitFDR) <- rownames(moduleTraitPvalue)
colnames(moduleTraitFDR) <- colnames(moduleTraitPvalue)

# Format labels (correlation and BH-corrected p-value)
textMatrix <- matrix(
  paste0(signif(moduleTraitCor, 2), "\n(", signif(moduleTraitFDR, 2), ")"),
  nrow = nrow(moduleTraitCor),
  ncol = ncol(moduleTraitCor)
)
rownames(textMatrix) <- rownames(moduleTraitCor)
colnames(textMatrix) <- colnames(moduleTraitCor)

# Plot heatmap
png("WGCNA_module_trait_heatmap_BH.png", width = 2000, height = 1600)
pheatmap(
  moduleTraitCor,
  display_numbers = textMatrix,           # Display correlation and BH-corrected p-values
  number_color = "black",
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  main = "WGCNA Module–Trait Relationships (BH FDR)",
  color = colorRampPalette(c("blue", "white", "red"))(1000),
  fontsize = 18,
  fontsize_number = 20,
  angle_col = 45
)
dev.off()



# ---- MODULE-LEVEL CENTRALITIES ----

# Prepare a list to hold results
module_centralities <- list()

for (mod in unique(moduleColors)) {
  
  # metabolites in this module
  module_genes <- colnames(data)[moduleColors == mod]
  
  # Subgraph of the module
  subgraph <- induced_subgraph(network, vids = V(network)[name %in% module_genes])
  
  # Compute standard centralities
  deg <- degree(subgraph, mode = "all")
  cls <- closeness(subgraph, normalized = TRUE)
  btw <- betweenness(subgraph, normalized = TRUE)
  
  # Laplacian matrix for this subgraph
  L <- laplacian_matrix(subgraph, normalized = TRUE, sparse = FALSE)
  # Laplacian centrality: node degree + sum of squared differences with neighbors
  laplacian_centrality <- diag(L %*% L)
  
  # Eigenvector centrality
  eig <- eigen_centrality(subgraph, directed = FALSE, scale = TRUE)$vector
  
  # Store results
  module_centralities[[mod]] <- data.frame(
    Gene = V(subgraph)$name,
    Module = mod,
    Degree = deg,
    Closeness = cls,
    Betweenness = btw,
    Laplacian = laplacian_centrality,
    Eigenvector = eig
  )
}

# Combine and save
module_centralities_df <- do.call(rbind, module_centralities)
write.csv(module_centralities_df, "WGCNA_centralities_per_module.csv", row.names = FALSE)




##KEGG ENRICHMENT##

# -------------------------------
# 2. Manual mapping (including multiple KEGG IDs)
# -------------------------------
manual_map <- list(
  total_c = "C00187",
  non_hdl_c = "C00187",
  remnant_c = "C00187",
  vldl_c = c("C00187","C09492","C00422","C00350"),
  clinical_ldl_c = c("C00187","C09492","C00422","C00350"),
  ldl_c = c("C00187","C09492","C00422","C00350"),
  hdl_c = c("C00187","C09492","C00422","C00350"),
  total_tg = "C00422",
  vldl_tg = "C00422",
  ldl_tg = "C00422",
  hdl_tg = "C00422",
  total_pl = "C00350",
  vldl_pl = "C00350",
  ldl_pl = "C00350",
  hdl_pl = "C00350",
  total_ce = "C09492",
  vldl_ce = "C09492",
  ldl_ce = "C09492",
  hdl_ce = "C09492",
  total_fc = "C00187",
  vldl_fc = "C00187",
  ldl_fc = "C00187",
  hdl_fc = "C00187",
  total_l = c("C00187","C09492","C00422","C00350"),
  vldl_l = c("C00187","C09492","C00422","C00350"),
  ldl_l = c("C00187","C09492","C00422","C00350"),
  hdl_l = c("C00187","C09492","C00422","C00350"),
  total_fa = c("C00157","C00208","C00122","C00395"),
  sfa = c("C00157","C00300"),
  mufa = c("C00061","C00342"),
  pufa = c("C00208","C00122","C00395"),
  omega_3 = c("C00122","C00395"),
  omega_6 = c("C00208","C00304"),
  la = "C00208",
  dha = "C00395",
  unsaturation = c("C00157","C00208","C00122","C00395"),
  omega_3_pct = c("C00122","C00395"),
  omega_6_pct = c("C00208","C00304"),
  pufa_pct = c("C00208","C00122","C00395"),
  mufa_pct = c("C00061","C00342"),
  sfa_pct = c("C00157","C00300"),
  pufa_by_mufa = c("C00208","C00122","C00395","C00061","C00342"),
  omega_6_by_omega_3 = c("C00208","C00304","C00122","C00395"),
  ala = "C00041",
  gln = "C00064",
  gly = "C00037",
  his = "C00087",
  total_bcaa = c("C00407","C00123","C00183"),
  ile = "C00407",
  leu = "C00123",
  val = "C00183",
  phe = "C00079",
  tyr = "C00082",
  glucose = "C00031",
  lactate = "C00186",
  pyruvate = "C00022",
  citrate = "C00158",
  glycerol = "C00236",
  bohbutyrate = "C00246",
  acetate = "C00033",
  acetoacetate = "C01091",
  acetone = "C00101",
  creatinine = "C00791",
  phosphatidylc = "C00350",
  sphingomyelins = "C00351",
  phosphoglyc = c("C00350","C00351"),
  apob = c("C00187","C09492","C00422","C00350"),
  apoa1 = c("C00187","C09492","C00422","C00350"),
  apob_by_apoa1 = c("C00187","C09492","C00422","C00350")
)

library(KEGGREST)
library(dplyr)

# -------------------------------
# 1. Flatten manual map to handle multiple KEGG IDs
# -------------------------------
expand_manual_map <- function(metabolites, manual_map) {
  ids <- unlist(lapply(metabolites, function(m) manual_map[[m]]))
  ids <- unique(ids)
  return(ids)
}

# -------------------------------
# 2. Prepare KEGG pathways (generic maps)
# -------------------------------
kegg_pathways <- keggList("pathway", "map")
pathway_ids <- names(kegg_pathways)

# Map compounds per pathway
pathway_compounds <- lapply(pathway_ids, function(pid) {
  cmpds <- keggLink("compound", pid)
  cmpds <- sub("cpd:", "", cmpds)
  cmpds <- unique(cmpds)
  if (length(cmpds) == 0) return(NULL)
  return(cmpds)
})
names(pathway_compounds) <- pathway_ids
# Remove empty pathways
pathway_compounds <- pathway_compounds[!sapply(pathway_compounds, is.null)]
kegg_pathways <- kegg_pathways[names(pathway_compounds)]

total_compounds <- length(unique(unlist(pathway_compounds)))

# -------------------------------
# 3. Module-level KEGG enrichment
# -------------------------------
module_enrichment <- list()

for (mod in unique(moduleColors)) {
  
  # Metabolites (genes) in this module
  module_genes <- colnames(data)[moduleColors == mod]
  
  # Map metabolites to KEGG IDs
  kegg_list <- expand_manual_map(module_genes, manual_map)
  
  # Skip modules with no mapped KEGG IDs
  if (length(kegg_list) == 0) next
  
  # Hypergeometric enrichment per pathway
  enrichment_results <- data.frame(
    PathwayID = character(),
    PathwayName = character(),
    Hits = integer(),
    Pvalue = numeric(),
    stringsAsFactors = FALSE
  )
  
  for (pid in names(pathway_compounds)) {
    pathway_comp <- pathway_compounds[[pid]]
    hits <- length(intersect(kegg_list, pathway_comp))
    pathway_size <- length(pathway_comp)
    
    if (hits == 0) next
    
    pval <- phyper(hits-1, pathway_size, total_compounds - pathway_size,
                   length(kegg_list), lower.tail = FALSE)
    
    enrichment_results <- rbind(enrichment_results, data.frame(
      PathwayID = pid,
      PathwayName = kegg_pathways[pid],
      Hits = hits,
      Pvalue = pval,
      stringsAsFactors = FALSE
    ))
  }
  
  # Adjust p-values for multiple testing (FDR)
  if (nrow(enrichment_results) > 0) {
    enrichment_results$FDR <- p.adjust(enrichment_results$Pvalue, method = "BH")
    enrichment_results$Bonferroni <- p.adjust(enrichment_results$Pvalue, method = "bonferroni")
    
    # Keep only truly enriched pathways (FDR <= 0.05)
    enrichment_results <- enrichment_results[enrichment_results$FDR <= 0.05, ]
    enrichment_results <- enrichment_results[order(enrichment_results$FDR), ]
  }
  
  module_enrichment[[mod]] <- enrichment_results
}

# -------------------------------
# 4. Save results per module
# -------------------------------
for (mod in names(module_enrichment)) {
  df <- module_enrichment[[mod]]
  if (nrow(df) > 0) {
    write.csv(df, paste0("KEGG_enrichment_module_", mod, ".csv"), row.names = FALSE)
  }
}
