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


# Choose the soft-thresholding power
powers <- c(1:20) # Test a range of powers
sft <- pickSoftThreshold(data, powerVector = powers, verbose = 5)

# Plot Scale-Free Topology Fit
png("WGCNA_scale_free_topology_fit_genomics.png", width = 1200, height = 800)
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
write.csv(tom_df, "WGCNA_gene_network_edges_genomics.csv", row.names = FALSE)


# Flatten the TOM into a long data frame and get top edges
TOM_melt <- as.data.frame(as.table(TOM_matrix))
TOM_melt <- TOM_melt[TOM_melt$Freq > 0 & TOM_melt$Var1 != TOM_melt$Var2, ]
TOM_melt <- TOM_melt[order(-TOM_melt$Freq), ]

# Keep top N strongest edges to simplify the graph
topEdges <- head(TOM_melt, 1000)

# Create an igraph graph object and remove duplicate edges
network <- graph_from_data_frame(topEdges, directed = FALSE)
network <- simplify(network, remove.multiple = TRUE, remove.loops = TRUE)


### Network PERMUTATION
nPerm <- 10
# Observed modules
obs_modules <- split(names(netwk$colors), netwk$colors)
module_names <- names(obs_modules)

# Function to check exact module matches
exact_match <- function(obs_modules, perm_modules) {
  sapply(obs_modules, function(obs_genes) {
    any(sapply(perm_modules, function(pm) identical(sort(obs_genes), sort(pm))))
  })
}

matches <- numeric(nPerm)

for (i in 1:nPerm) {
  # 1) permute gene expression independently
  data_perm <- apply(data, 2, sample)
  
  # 2) recompute adjacency + TOM
  adj_perm <- adjacency(data_perm, power = selected_power, type = "signed")
  TOM_perm <- TOMsimilarity(adj_perm)
  
  # 3) get modules
  dissTOM_perm <- 1 - TOM_perm
  geneTree_perm <- hclust(as.dist(dissTOM_perm), method = "average")
  modules_perm <- cutreeDynamic(dendro = geneTree_perm, distM = dissTOM_perm,
                                deepSplit = 2, pamRespectsDendro = FALSE,
                                minClusterSize = 5)
  perm_modules <- split(names(modules_perm), modules_perm)
  
  # 4) check exact matches
  matches[i] <- mean(exact_match(obs_modules, perm_modules))
}

# Empirical p-value: fraction of permutations where at least one module matches exactly
p_value <- mean(matches > 0)
cat("Empirical p-value (any module exactly reproduced):", p_value, "\n")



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

# Scale node sizes: larger nodes for highly connected genes
V(network)$size <- 5 + (node_degrees / max(node_degrees)) * 10  # Min size 5, max 15

# Assign gene names as labels
V(network)$label <- V(network)$name  

# Layout for filtered network
layout2 <- layout_with_fr(network)

# Enhanced plot 2: Filtered network (only strong correlations), labeled with gene names
png("WGCNA_Network_Visualisation_genomics.png", width = 4000, height = 3000)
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
png("WGCNA_network_ggraph_genomics.png", width = 5000, height = 4000, res = 300)

ggraph(network_tidy, layout = "fr") +
  geom_edge_link(alpha = 0.1, color = "grey70") +
  geom_node_point(aes(color = ModuleColor, size = Degree)) +
  geom_node_text(aes(label = name), repel = TRUE, size = 2.5, color = "black") +  # node labels
  scale_color_identity() +  # use WGCNA colors directly
  scale_size(range = c(3, 12)) +  # adjust size range
  theme_void() +
  labs(title = "WGCNA Gene Co-Expression Network\n(Colored by Module, Size by Degree)")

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



# Plot heatmap using adjusted p-values in labels
png("WGCNA_module_trait_heatmap_genomics_BH.png", width = 2000, height = 1600)
pheatmap(
  moduleTraitCor,
  display_numbers = textMatrix,
  number_color = "black",
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  main = "WGCNA Module–Trait Relationships (BH-adjusted)",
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
write.csv(module_centralities_df, "WGCNA_centralities_per_module_genomics.csv", row.names = FALSE)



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
    write.csv(df, paste0("KEGG_enrichment_genes_module_", mod, ".csv"), row.names = FALSE)
  }
}



##  GO enrichment WGCNA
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
    write.csv(enrichment_results, paste0("WGCNA_GO_enrichment_module_", mod, ".csv"), row.names = FALSE)
    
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
    
    ggsave(paste0("WGCNA_GO_enrichment_dotplot_module_", mod, ".png"), plot = p, width = 10, height = 7)
  }
}