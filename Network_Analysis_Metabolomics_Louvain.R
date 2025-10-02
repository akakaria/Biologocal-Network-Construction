#install.packages("Hmisc")
#install.packages("igraph")

# Libraries
library(Hmisc)
library(igraph)
library(readr)
library(ggraph)
library(tidygraph)
library(pheatmap)

# Set working directory
setwd("C:/Users/Annitso/Desktop/BIOINFO/Διπλωματική Εργασία/Μελέτη Ηπείρου/Metabolomics")

# Load the dataset
data_full <- read_delim("combined_file.csv", delim = ";")
expr_matrix <- data_full[, 35:284]  # samples as rows, metabolites as columns

# Compute correlation matrix
cor_results <- rcorr(as.matrix(expr_matrix), type = "pearson")
cor_matrix <- cor_results$r

# Create full edge list for Louvain clustering
full_cor_mat <- cor_matrix
full_cor_mat[lower.tri(full_cor_mat, diag = TRUE)] <- NA
full_edges <- as.data.frame(as.table(full_cor_mat), stringsAsFactors = FALSE)
full_edges <- na.omit(full_edges)
colnames(full_edges) <- c("gene1", "gene2", "weight")
full_edges$weight <- as.numeric(full_edges$weight)
full_edges$weight <- abs(full_edges$weight)

# Build full graph and run Louvain clustering
g_full <- graph_from_data_frame(full_edges, directed = FALSE)
louvain_clusters <- cluster_louvain(g_full)
V(g_full)$community <- membership(louvain_clusters)


# ---- Permutation test for Louvain clustering significance ----
set.seed(123)  # for reproducibility
n_perm <- 100  # number of random networks

# 1. Compute real modularity
real_modularity <- modularity(louvain_clusters)
cat("✅ Real network modularity:", real_modularity, "\n")

# 2. Generate random graphs and compute modularity
perm_modularities <- numeric(n_perm)

for (i in 1:n_perm) {
  # Rewire network while preserving degree distribution
  g_random <- rewire(g_full, with = keeping_degseq(niter = ecount(g_full) * 10))
  
  # Re-run Louvain on randomized network
  louvain_rand <- cluster_louvain(g_random)
  perm_modularities[i] <- modularity(louvain_rand)
}

# 3. Compare modularities
p_value <- mean(perm_modularities >= real_modularity)
cat("🔬 Permutation p-value (modularity):", p_value, "\n")

# 4. Optional: Visualize distribution
hist(
  perm_modularities,
  main = "Permutation Test – Louvain Modularity",
  xlab = "Modularity (Random Graphs)",
  breaks = 20,
  col = "lightblue"
)
abline(v = real_modularity, col = "red", lwd = 3)
legend("topright", legend = c("Real modularity"), col = "red", lwd = 3)



# --- Keep only top 1000 edges for plotting ---
plot_edges <- full_edges[order(-abs(full_edges$weight)), ][1:1000, ]
g_plot <- graph_from_data_frame(plot_edges, directed = FALSE)

# Transfer community assignments to plotting graph
V(g_plot)$community <- V(g_full)$community[match(V(g_plot)$name, V(g_full)$name)]

# Compute degree for node sizing
V(g_plot)$degree <- degree(g_plot)

# ---- igraph plot ----
png("Louvain_Network_Visualisation.png", width = 3000, height = 3000, res = 300)
plot(
  g_plot,
  vertex.size = 2 + 6 * (V(g_plot)$degree / max(V(g_plot)$degree)),
  vertex.color = as.factor(V(g_plot)$community),
  vertex.label = V(g_plot)$name,
  vertex.label.cex = 0.7,
  vertex.label.color = "black",
  edge.width = abs(E(g_plot)$weight) * 2,
  main = "Metabolite Co-expression Network\n(Louvain Clusters, Node size ~ Degree)"
)
dev.off()

# ---- ggraph plot ----
g_tidy <- as_tbl_graph(g_plot) %>%
  mutate(
    degree = centrality_degree(),
    community = as.factor(community)
  )

png("Louvain_Network_Visualisation_ggraph.png", width = 3000, height = 3000, res = 300)
ggraph(g_tidy, layout = "fr") +
  geom_edge_link(alpha = 0.3, aes(width = abs(weight)), color = "grey70") +
  geom_node_point(aes(color = community, size = degree)) +
  geom_node_text(aes(label = name), size = 2, repel = TRUE) +
  scale_size(range = c(1, 8)) +
  theme_void() +
  ggtitle("Top 1000 Edges – Louvain Metabolite Co-expression Network")
dev.off()



# ---- Trait data ----
traitData <- data_full[, c("s2m", "s2sya")]
rownames(traitData) <- rownames(expr_matrix)

# ---- Compute module eigengenes manually (PC1 of each module) ----
communities <- membership(louvain_clusters)
eigengenes <- list()

for (module in unique(communities)) {
  module_genes <- names(communities[communities == module])
  module_expr <- expr_matrix[, module_genes, drop = FALSE]
  if (ncol(module_expr) > 1) {
    pca <- prcomp(module_expr, scale. = TRUE)
    eigengenes[[as.character(module)]] <- pca$x[, 1]
  } else {
    eigengenes[[as.character(module)]] <- scale(module_expr[, 1])
  }
}

MEs <- as.data.frame(eigengenes)

# Correlations
moduleTraitCor <- cor(MEs, traitData, use = "p")
rc <- rcorr(as.matrix(cbind(MEs, traitData)))
moduleTraitPvalue <- rc$P[1:ncol(MEs), (ncol(MEs) + 1):(ncol(MEs) + ncol(traitData))]

# ✅ Apply Benjamini-Hochberg correction to all p-values before plotting
moduleTraitPvalue_adj <- matrix(
  p.adjust(as.vector(moduleTraitPvalue), method = "BH"),
  nrow = nrow(moduleTraitPvalue),
  ncol = ncol(moduleTraitPvalue),
  dimnames = dimnames(moduleTraitPvalue)
)

# Prepare labels (using adjusted p-values)
textMatrix <- matrix(
  paste0(signif(moduleTraitCor, 2), "\n(FDR=", signif(moduleTraitPvalue_adj, 2), ")"),
  nrow = nrow(moduleTraitCor),
  ncol = ncol(moduleTraitCor)
)
rownames(textMatrix) <- rownames(moduleTraitCor)
colnames(textMatrix) <- colnames(moduleTraitCor)

# Plot heatmap
png("Louvain_module_trait_heatmap.png", width = 2000, height = 1600)
pheatmap(
  moduleTraitCor,
  display_numbers = textMatrix,           # Display correlation scores
  number_color = "black",                 # Color of correlation scores
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  main = "Louvain Module–Trait Relationships",
  color = colorRampPalette(c("blue", "white", "red"))(1000),
  fontsize = 18,                          # Size of row & column labels
  fontsize_number = 20,                   # Size of correlation numbers
  angle_col = 45                          # Rotate column labels if needed
)
dev.off()



## CENTARLITIES PER MODULE ##
V(g_plot)$community <- membership(louvain_clusters)[V(g_plot)$name]

# Step 6: Compute centrality measures per module on top-1000-edge network
# Function to compute Laplacian centrality
laplacian_centrality <- function(graph) {
  deg <- degree(graph)
  lap_cent <- numeric(vcount(graph))
  for (v in V(graph)) {
    neighbors_deg <- deg[neighbors(graph, v)]
    lap_cent[v] <- deg[v]^2 + deg[v] + 2 * sum(neighbors_deg)
  }
  return(lap_cent)
}

# Step 6: Compute centrality measures per module on top-1000-edge network
centrality_results_top <- data.frame()
for (com in unique(V(g_plot)$community)) {
  subgraph <- induced_subgraph(g_plot, V(g_plot)[community == com])
  
  eig_cent <- eigen_centrality(subgraph, directed = FALSE, scale = TRUE)$vector
  
  centrality_results_top <- rbind(
    centrality_results_top,
    data.frame(
      gene = V(subgraph)$name,
      community = com,
      degree = degree(subgraph),
      betweenness = betweenness(subgraph),
      closeness = closeness(subgraph),
      laplacian = laplacian_centrality(subgraph),
      eigenvector = eig_cent
    )
  )
}

write.csv(centrality_results_top, "Louvain_centralities_per_module.csv", row.names = FALSE)


##ENRICHMENT##
library(KEGGREST)
library(dplyr)

# ---- Manual metabolite → KEGG ID map ----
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

expand_manual_map <- function(metabolites, manual_map) {
  ids <- unlist(lapply(metabolites, function(m) manual_map[[m]]))
  ids <- unique(ids)
  ids[!is.na(ids)]
}

# ---- Download KEGG pathway data ----
kegg_pathways <- keggList("pathway", "map")
pathway_ids <- names(kegg_pathways)

pathway_compounds <- lapply(pathway_ids, function(pid) {
  cmpds <- keggLink("compound", pid)
  cmpds <- sub("cpd:", "", cmpds)
  cmpds <- unique(cmpds)
  if (length(cmpds) == 0) return(NULL)
  return(cmpds)
})
names(pathway_compounds) <- pathway_ids
pathway_compounds <- pathway_compounds[!sapply(pathway_compounds, is.null)]
kegg_pathways <- kegg_pathways[names(pathway_compounds)]

total_compounds <- length(unique(unlist(pathway_compounds)))

# ---- Enrichment per cluster ----
louvain_enrichment <- list()

for (com in unique(communities)) {
  cluster_genes <- names(communities[communities == com])
  kegg_list <- expand_manual_map(cluster_genes, manual_map)
  print(kegg_list)
  if (length(kegg_list) == 0) next
  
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
    
    pval <- phyper(hits - 1, pathway_size, total_compounds - pathway_size,
                   length(kegg_list), lower.tail = FALSE)
    
    enrichment_results <- rbind(enrichment_results, data.frame(
      PathwayID = pid,
      PathwayName = kegg_pathways[pid],
      Hits = hits,
      Pvalue = pval,
      stringsAsFactors = FALSE
    ))
  }
  
  if (nrow(enrichment_results) > 0) {
    enrichment_results$FDR <- p.adjust(enrichment_results$Pvalue, method = "BH")
    enrichment_results$Bonferroni <- p.adjust(enrichment_results$Pvalue, method = "bonferroni")
    enrichment_results <- enrichment_results[enrichment_results$FDR <= 0.05, ]
    enrichment_results <- enrichment_results[order(enrichment_results$FDR), ]
  }
  print(enrichment_results)
  louvain_enrichment[[com]] <- enrichment_results
}

# ---- Save enrichment results ----
for (com in unique(communities)) {
  df <- louvain_enrichment[[com]]
  if (nrow(df) > 0) {
    write.csv(df, paste0("KEGG_enrichment_Louvain_cluster_", com, ".csv"), row.names = FALSE)
  }
}
