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
library(doParallel)

source("C:/Users/Annitso/Desktop/BIOINFO/Διπλωματική Εργασία/Μελέτη Ηπείρου/Metabolomics/csuWGCNA/csuWGCNA-master/source code/hpickSoftThreshold.r")
source("C:/Users/Annitso/Desktop/BIOINFO/Διπλωματική Εργασία/Μελέτη Ηπείρου/Metabolomics/csuWGCNA/csuWGCNA-master/source code/Hadjacency.r")


# Set working directory
setwd("C:/Users/Annitso/Desktop/BIOINFO/Διπλωματική Εργασία/Μελέτη Ηπείρου/Genomics")

# Load merged file
data_full <- read_delim("genes_with_traits.csv", delim = ";")

# Separate expression data (everything except id and last 2 columns)
data <- data_full[, 2:(ncol(data_full)-2)]
data <- as.data.frame(lapply(data, as.numeric))
rownames(data) <- data_full$id   # samples as row names

# Extract traits (last 2 columns)
traitData <- data_full[, (ncol(data_full)-1):ncol(data_full)]
rownames(traitData) <- data_full$id

# Check for good genes and samples
gsg <- goodSamplesGenes(data, verbose = 3)
if (!gsg$allOK) {
  data <- data[gsg$goodSamples, gsg$goodGenes]
  traitData <- traitData[gsg$goodSamples, , drop = FALSE]
}


# Register parallel backend
nThreads <- parallel::detectCores() - 1
cl <- makeCluster(nThreads)
registerDoParallel(cl)


# Choose the soft-thresholding power
# 1. csu power selection
# 1. Select soft-thresholding power using csu method
csu_sft <- hpickSoftThreshold(
  data,                     # expression data: genes in columns, samples in rows
  powerVector = 1:20,
  corFnc = bicor,           # robust biweight midcorrelation
  networkType = "hybrid2",
  verbose = 5
)
#selected_power <- csu_sft$powerEstimate

# Plot Scale-Free Topology Fit
png("csu_scale_free_topology_fit_genomics.png", width = 1200, height = 800)
plot(csu_sft$fitIndices[,1], -sign(csu_sft$fitIndices[,3]) * csu_sft$fitIndices[,2], type="o",
     xlab="Soft Threshold (Power)", ylab="Scale Free Topology Model Fit", main="Soft Thresholding Power Selection")
abline(h=0.9, col="red")  # We typically choose the lowest power where R² > 0.9
dev.off()

stopCluster(cl)  # stop cluster

# Select optimal power (modify as needed based on plot inspection)
selected_power <- 8  # Adjust based on scale-free topology fit

# 2. Build csu adjacency matrix using hybrid correlations
csu_adj <- Hadjacency(
  datExpr = data,
  type = "hybrid2",
  power = selected_power,
  corFnc = "bicor"
)

# 3. Calculate TOM using hybrid adjacency
TOM <- TOMsimilarity(csu_adj)


# --- Add these after TOM computation ---
dissTOM <- 1 - TOM
geneTree <- hclust(as.dist(dissTOM), method = "average")
dynamicModules <- cutreeDynamic(dendro = geneTree, distM = dissTOM,
                                deepSplit = 2, pamRespectsDendro = FALSE,
                                minClusterSize = 5)



TOM_matrix <- as.matrix(TOM)
# Assign gene names to TOM matrix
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
write.csv(tom_df, "csuWGCNA_gene_network_edges_genomics.csv", row.names = FALSE)

# --- Permutation test for TOM ---
nPerm <- 100  # number of permutations
TOM_stat_perm <- numeric(nPerm)

# Observed statistic: mean TOM of upper triangle
TOM_obs <- TOM
TOM_stat_obs <- mean(TOM_obs[upper.tri(TOM_obs)])

set.seed(123)
for (i in 1:nPerm) {
  # Permute each column independently
  data_perm <- data
  for (j in 1:ncol(data_perm)) {
    data_perm[, j] <- sample(data_perm[, j])
  }
  
  # Recompute adjacency and TOM
  adj_perm <- Hadjacency(
    datExpr = data_perm,
    type = "hybrid2",
    power = selected_power,
    corFnc = "bicor"
  )
  TOM_perm <- TOMsimilarity(adj_perm)
  
  # Compute the same summary statistic
  TOM_stat_perm[i] <- mean(TOM_perm[upper.tri(TOM_perm)])
  
  cat("Permutation", i, "mean TOM:", TOM_stat_perm[i], "\n")
}

# Compute p-value
p_TOM <- mean(TOM_stat_perm >= TOM_stat_obs)

cat("Observed mean TOM:", TOM_stat_obs, "\n")
cat("Permutation test p-value (TOM):", p_TOM, "\n")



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
moduleColors <- labels2colors(dynamicModules)

# Assign node colors based on module colors
V(network)$color <- moduleColors[match(V(network)$name, colnames(data))]

# Compute node degrees (connectivity)
node_degrees <- degree(network, mode = "all")

# Scale node sizes: larger nodes for highly connected genes
V(network)$size <- 5 + (node_degrees / max(node_degrees)) * 10  # Min size 5, max 15

# Assign gene names as labels
V(network)$label <- V(network)$name  

# Layout for filtered network
layout2 <- layout_with_fr(network)

# Enhanced plot 2: Filtered network (only strong correlations), labeled with gene names
png("csuWGCNA_Network_Visualisation_genomics.png", width = 4000, height = 3000)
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
     main = "Filtered Gene Network (Top 1000 edges)")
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
png("csuWGCNA_network_ggraph_genomics.png", width = 5000, height = 4000, res = 300)

ggraph(network_tidy, layout = "fr") +
  geom_edge_link(alpha = 0.1, color = "grey70") +
  geom_node_point(aes(color = ModuleColor, size = Degree)) +
  geom_node_text(aes(label = name), repel = TRUE, size = 2.5, color = "black") +  # node labels
  scale_color_identity() +  # use WGCNA colors directly
  scale_size(range = c(3, 12)) +  # adjust size range
  theme_void() +
  labs(title = "csuWGCNA Gene Co-Expression Network\n(Colored by Module, Size by Degree)")

dev.off()


### DISEASES HEATMAP ###

MEs <- moduleEigengenes(data, colors = moduleColors)$eigengenes

# Optionally rename MEs for clarity
MEs <- orderMEs(MEs)

# ---- MODULE–TRAIT CORRELATION WITH BH CORRECTION ----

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




png("csuWGCNA_module_trait_heatmap_genomics.png", width = 2000, height = 1600)
pheatmap(
  moduleTraitCor,
  display_numbers = textMatrix,           # Display correlation scores
  number_color = "black",                 # Color of correlation scores
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  main = "csuWGCNA Module–Trait Relationships",
  color = colorRampPalette(c("blue", "white", "red"))(1000),
  fontsize = 18,                          # Size of row & column labels
  fontsize_number = 20,                   # Size of correlation numbers
  angle_col = 45                          # Rotate column labels if needed
)
dev.off()


# ---- MODULE-LEVEL CENTRALITIES ----

# Prepare a list to hold results
module_centralities <- list()

for (mod in unique(moduleColors)) {
  
  # Genes in this module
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
  
  # Compute eigenvector centrality
  eig_cent <- eigen_centrality(subgraph, directed = FALSE, scale = TRUE)$vector
  
  # Store results
  module_centralities[[mod]] <- data.frame(
    Gene = V(subgraph)$name,
    Module = mod,
    Degree = deg,
    Closeness = cls,
    Betweenness = btw,
    Laplacian = laplacian_centrality,
    Eigenvector = eig_cent
  )
}

# Combine and save
module_centralities_df <- do.call(rbind, module_centralities)
write.csv(module_centralities_df, "csuWGCNA_centralities_per_module_genomics.csv", row.names = FALSE)

library(KEGGREST)
library(dplyr)

BiocManager::install("org.Hs.eg.db")

library(org.Hs.eg.db)
library(AnnotationDbi)

# -------------------------------
# 1. Prepare KEGG pathways (generic)
# -------------------------------
# Here we use human KEGG genes (hsa)
kegg_pathways <- keggList("pathway", "hsa")
pathway_ids <- names(kegg_pathways)


# Map genes per pathway
pathway_genes <- lapply(pathway_ids, function(pid) {
  genes <- keggLink("hsa", pid)       # genes linked to this pathway
  genes <- sub("hsa:", "", genes)     # remove 'hsa:' prefix
  genes <- unique(genes)
  if (length(genes) == 0) return(NULL)
  return(genes)
})
names(pathway_genes) <- pathway_ids
# Remove empty pathways
pathway_genes <- pathway_genes[!sapply(pathway_genes, is.null)]
kegg_pathways <- kegg_pathways[names(pathway_genes)]
head(kegg_pathways)
total_genes <- length(unique(unlist(pathway_genes)))

# -------------------------------
# 2. Module-level KEGG enrichment for genes
# -------------------------------
module_enrichment_genes <- list()

for (mod in unique(moduleColors)) {
  
  # Genes in this module (gene symbols or IDs as in your data)
  module_genes <- colnames(data)[moduleColors == mod]
  
  # Map symbols to Entrez IDs
  entrez_ids <- mapIds(org.Hs.eg.db,
                       keys = module_genes,
                       column = "ENTREZID",
                       keytype = "SYMBOL",
                       multiVals = "first")  # choose first if multiple
  entrez_ids <- na.omit(entrez_ids)
  
  # Map module genes to KEGG gene IDs
  # If your data uses gene symbols, you may need a conversion to KEGG IDs
  kegg_list <- entrez_ids  # assume they are KEGG gene IDs for simplicity
  head(kegg_list)
  if (length(kegg_list) == 0) next
  
  enrichment_results <- data.frame(
    PathwayID = character(),
    PathwayName = character(),
    Description = character(),
    Hits = integer(),
    Pvalue = numeric(),
    stringsAsFactors = FALSE
  )
  
  for (pid in names(pathway_genes)) {
    pathway_gene_set <- pathway_genes[[pid]]
    hits <- length(intersect(kegg_list, pathway_gene_set))
    pathway_size <- length(pathway_gene_set)
    
    if (hits == 0) next
    
    pval <- phyper(hits-1, pathway_size, total_genes - pathway_size,
                   length(kegg_list), lower.tail = FALSE)
    
    enrichment_results <- rbind(enrichment_results, data.frame(
      PathwayID = pid,
      PathwayName = kegg_pathways[pid],
      Hits = hits,
      Pvalue = pval,
      stringsAsFactors = FALSE
    ))
  }
  
  # FDR correction and keep only significant pathways
  if (nrow(enrichment_results) > 0) {
    enrichment_results$FDR <- p.adjust(enrichment_results$Pvalue, method = "BH")
    enrichment_results$Bonferroni <- p.adjust(enrichment_results$Pvalue, method = "bonferroni")
    enrichment_results <- enrichment_results[enrichment_results$FDR <= 0.05, ]
    enrichment_results <- enrichment_results[order(enrichment_results$FDR), ]
  }
  
  module_enrichment_genes[[mod]] <- enrichment_results
}

# -------------------------------
# 3. Save results per module
# -------------------------------
for (mod in names(module_enrichment_genes)) {
  df <- module_enrichment_genes[[mod]]
  if (nrow(df) > 0) {
    write.csv(df, paste0("csuWGCNA_KEGG_enrichment_genes_module_", mod, ".csv"), row.names = FALSE)
  }
}



# -------------------------------
# 4. GO enrichment for csuWGCNA modules
# -------------------------------
##  GO enrichment
library(AnnotationDbi)
library(ggplot2)
library(GO.db)

# Map GO -> Entrez gene sets
go_terms <- as.list(org.Hs.egGO2ALLEGS)
go_terms <- go_terms[!sapply(go_terms, is.null)]

# Keep term objects (for names and ontology types)
go_term_info <- as.list(GOTERM)

# Total background
total_genes <- length(unique(unlist(go_terms)))

# -------------------------------
# 2. Module-level GO enrichment
# -------------------------------
module_enrichment_GO <- list()

for (mod in unique(moduleColors)) {
  
  # Genes in this module
  module_genes <- colnames(data)[moduleColors == mod]
  
  # Map to ENTREZ IDs
  entrez_ids <- mapIds(org.Hs.eg.db,
                       keys = module_genes,
                       column = "ENTREZID",
                       keytype = "SYMBOL",
                       multiVals = "first")
  entrez_ids <- entrez_ids[!is.na(entrez_ids) & entrez_ids != ""]
  if (length(entrez_ids) == 0) next
  
  
  enrichment_results <- data.frame(
    GO_ID = character(),
    Term = character(),
    Ontology = character(),
    Hits = integer(),
    Pvalue = numeric(),
    stringsAsFactors = FALSE
  )
  
  # Hypergeometric test per GO term
  for (go_id in names(go_terms)) {
    go_gene_set <- go_terms[[go_id]]
    hits <- length(intersect(entrez_ids, go_gene_set))
    go_size <- length(go_gene_set)
    if (hits == 0) next
    
    pval <- phyper(hits - 1, go_size, total_genes - go_size,
                   length(entrez_ids), lower.tail = FALSE)
    
    term_obj <- go_term_info[[go_id]]
    term_name <- if (!is.null(term_obj)) Term(term_obj) else "Unknown"
    ontology_type <- if (!is.null(term_obj)) Ontology(term_obj) else "NA"
    
    enrichment_results <- rbind(enrichment_results, data.frame(
      GO_ID = go_id,
      Term = term_name,
      Ontology = ontology_type,
      Hits = hits,
      Pvalue = pval,
      stringsAsFactors = FALSE
    ))
  }
  
  # Adjust p-values
  if (nrow(enrichment_results) > 0) {
    enrichment_results$FDR <- p.adjust(enrichment_results$Pvalue, method = "BH")
    enrichment_results$Bonferroni <- p.adjust(enrichment_results$Pvalue, method = "bonferroni")
    enrichment_results <- enrichment_results[enrichment_results$FDR <= 0.05, ]
    enrichment_results <- enrichment_results[order(enrichment_results$FDR), ]
  }
  
  module_enrichment_GO[[mod]] <- enrichment_results
  
  # Save only if there are non-NA values
  if (nrow(enrichment_results) > 0 && sum(!is.na(enrichment_results$Hits)) > 0) {
    module_enrichment_GO[[mod]] <- enrichment_results
    write.csv(enrichment_results, paste0("csuWGCNA_GO_enrichment_module_", mod, ".csv"), row.names = FALSE)
    
    # Dotplot
    top_terms <- head(enrichment_results, 10)
    top_terms$Term <- factor(top_terms$Term, levels = rev(top_terms$Term))
    
    p <- ggplot(top_terms, aes(x = Hits, y = Term)) +
      geom_point(aes(size = Hits, color = -log10(FDR))) +
      facet_wrap(~Ontology, scales = "free_y") +
      scale_color_gradient(low = "blue", high = "red") +
      labs(
        title = paste("GO Enrichment (All Ontologies) - Module", mod),
        x = "Number of Genes",
        y = "GO Term",
        color = "-log10(FDR)"
      ) +
      theme_minimal(base_size = 14)
    
    ggsave(paste0("csuWGCNA_GO_enrichment_dotplot_module_", mod, ".png"), plot = p, width = 10, height = 7)
  }
}
