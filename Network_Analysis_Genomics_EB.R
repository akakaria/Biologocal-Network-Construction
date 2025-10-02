# ---------------------------
# Edge Betweenness (EB) Clustering & Trait Analysis
# ---------------------------

# Libraries
library(Hmisc)
library(igraph)
library(readr)
library(ggraph)
library(tidygraph)
library(pheatmap)

# Set working directory
setwd("C:/Users/Annitso/Desktop/BIOINFO/Διπλωματική Εργασία/Μελέτη Ηπείρου/Genomics")

# ---------------------------
# Load dataset
# ---------------------------
data_full <- read_delim("genes_with_traits.csv", delim = ";")

# Genes: all columns except id and last 2 (traits)
expr_matrix <- data_full[, 2:(ncol(data_full)-2)]
expr_matrix <- as.data.frame(lapply(expr_matrix, as.numeric))  # ensure numeric

# Traits: last 2 columns
traitData <- data_full[, (ncol(data_full)-1):ncol(data_full)]
colnames(traitData) <- c("s2m", "s2sya")
rownames(traitData) <- rownames(expr_matrix)

# ---------------------------
# Compute correlation matrix & edges
# ---------------------------
cor_results <- rcorr(as.matrix(expr_matrix), type = "pearson")
cor_matrix <- cor_results$r

full_cor_mat <- cor_matrix
full_cor_mat[lower.tri(full_cor_mat, diag = TRUE)] <- NA
full_edges <- as.data.frame(as.table(full_cor_mat), stringsAsFactors = FALSE)
full_edges <- na.omit(full_edges)
colnames(full_edges) <- c("gene1", "gene2", "weight")
full_edges$weight <- abs(as.numeric(full_edges$weight))

# ---------------------------
# Build graph and EB clustering
# ---------------------------
# Keep top 2000 edges for EB clustering
top_edges_for_eb <- full_edges[order(-full_edges$weight), ][1:2000, ]
g_full <- graph_from_data_frame(top_edges_for_eb, directed = FALSE)
betweenness_clusters <- cluster_edge_betweenness(g_full)
V(g_full)$community <- membership(betweenness_clusters)

### --- PERMUTATION TEST FOR EDGE-BETWEENNESS CLUSTERING ---

set.seed(123)  # for reproducibility
n_perm <- 100  # number of random networks

# 1. Compute real modularity
real_modularity <- modularity(betweenness_clusters)
cat("✅ Real network modularity:", real_modularity, "\n")

# 2. Generate random graphs and compute modularity
perm_modularities <- numeric(n_perm)

for (i in 1:n_perm) {
  # Rewire network while preserving degree distribution
  g_random <- rewire(g_full, with = keeping_degseq(niter = ecount(g_full) * 10))
  
  # Re-run Louvain on randomized network
  louvain_rand <- cluster_edge_betweenness(g_random)
  perm_modularities[i] <- modularity(louvain_rand)
}

# 3. Compare modularities
p_value <- mean(perm_modularities >= real_modularity)
cat("🔬 Permutation p-value (modularity):", p_value, "\n")


# ---------------------------
# Keep top 1000 edges for plotting
# ---------------------------
top_edges_plot <- full_edges[order(-full_edges$weight), ][1:1000, ]
g_plot <- graph_from_data_frame(top_edges_plot, directed = FALSE)
V(g_plot)$community <- V(g_full)$community[match(V(g_plot)$name, V(g_full)$name)]
V(g_plot)$degree <- degree(g_plot)

# ---------------------------
# Compute module eigengenes (PC1)
# ---------------------------
communities <- membership(betweenness_clusters)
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

# ---------------------------
# Module–trait correlations
# ---------------------------
moduleTraitCor <- cor(MEs, traitData, use = "pairwise.complete.obs")
rc <- rcorr(as.matrix(cbind(MEs, traitData)))
moduleTraitPvalue <- rc$P[1:ncol(MEs), (ncol(MEs)+1):(ncol(MEs)+ncol(traitData))]

# ---------------------------
# Apply BH correction
# ---------------------------
moduleTraitFDR <- matrix(p.adjust(as.vector(moduleTraitPvalue), method = "BH"),
                         nrow = nrow(moduleTraitPvalue),
                         ncol = ncol(moduleTraitPvalue))
rownames(moduleTraitFDR) <- rownames(moduleTraitPvalue)
colnames(moduleTraitFDR) <- colnames(moduleTraitPvalue)

# Update heatmap labels to show FDR-corrected p-values
textMatrix <- matrix(
  paste0(signif(moduleTraitCor, 2), "\n(", signif(moduleTraitFDR, 2), ")"),
  nrow = nrow(moduleTraitCor),
  ncol = ncol(moduleTraitCor)
)
rownames(textMatrix) <- rownames(moduleTraitCor)
colnames(textMatrix) <- colnames(moduleTraitCor)

# ---------------------------
# Plot module–trait heatmap
# ---------------------------
png("EB_module_trait_heatmap_genomics.png", width = 2000, height = 1600)
pheatmap(
  moduleTraitCor,
  display_numbers = textMatrix,
  number_color = "black",
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  main = "EB Module–Trait Relationships",
  color = colorRampPalette(c("blue", "white", "red"))(1000),
  fontsize = 18,
  fontsize_number = 20,
  angle_col = 45
)
dev.off()

# ---------------------------
# Compute centralities per module
# ---------------------------
laplacian_centrality <- function(graph) {
  deg <- degree(graph)
  lap_cent <- numeric(vcount(graph))
  for (v in V(graph)) {
    neighbors_deg <- deg[neighbors(graph, v)]
    lap_cent[v] <- deg[v]^2 + deg[v] + 2 * sum(neighbors_deg)
  }
  return(lap_cent)
}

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

write.csv(centrality_results_top, "EB_centralities_per_module_genomics.csv", row.names = FALSE)

# ---------------------------
# --- Original igraph plot ---
# ---------------------------
png("EB_Network_Visualisation.png", width = 3000, height = 3000, res = 300)
plot(
  g_plot,
  vertex.size = 2 + 6 * (V(g_plot)$degree / max(V(g_plot)$degree)),
  vertex.color = as.factor(V(g_plot)$community),
  vertex.label = V(g_plot)$name,
  vertex.label.cex = 0.7,
  vertex.label.color = "black",
  edge.width = abs(E(g_plot)$weight) * 2,
  main = "Gene Co-expression Network\n(EB Clusters, Node size ~ Degree)"
)
dev.off()

# ---------------------------
# --- Original ggraph plot ---
# ---------------------------
g_tidy <- as_tbl_graph(g_plot) %>%
  mutate(
    degree = centrality_degree(),
    community = as.factor(community)
  )

png("EB_Network_Visualisation_ggraph.png", width = 3000, height = 3000, res = 300)
ggraph(g_tidy, layout = "fr") +
  geom_edge_link(alpha = 0.3, aes(width = abs(weight)), color = "grey70") +
  geom_node_point(aes(color = community, size = degree)) +
  geom_node_text(aes(label = name), size = 2, repel = TRUE) +
  scale_size(range = c(1, 8)) +
  theme_void() +
  ggtitle("Top 1000 Edges – EB Gene Co-expression Network")
dev.off()


library(KEGGREST)
library(dplyr)
library(org.Hs.eg.db)
library(AnnotationDbi)

# -------------------------------
# 1. Prepare KEGG pathways (human)
# -------------------------------
kegg_pathways <- keggList("pathway", "hsa")
pathway_ids <- names(kegg_pathways)

pathway_genes <- lapply(pathway_ids, function(pid) {
  genes <- keggLink("hsa", pid)
  genes <- sub("hsa:", "", genes)
  genes <- unique(genes)
  if (length(genes) == 0) return(NULL)
  return(genes)
})
names(pathway_genes) <- pathway_ids
pathway_genes <- pathway_genes[!sapply(pathway_genes, is.null)]
kegg_pathways <- kegg_pathways[names(pathway_genes)]
total_genes <- length(unique(unlist(pathway_genes)))

# -------------------------------
# 2. Module-level KEGG enrichment for EB communities
# -------------------------------
# eb_clusters: output from igraph cluster_edge_betweenness()
eb_membership <- membership(betweenness_clusters)  # vector of gene -> cluster

module_enrichment_genes <- list()

for (mod in unique(eb_membership)) {
  
  # Genes in this EB module
  module_genes <- names(eb_membership[eb_membership == mod])
  
  # Map symbols to Entrez IDs
  entrez_ids <- mapIds(org.Hs.eg.db,
                       keys = module_genes,
                       column = "ENTREZID",
                       keytype = "SYMBOL",
                       multiVals = "first")
  entrez_ids <- na.omit(entrez_ids)
  if (length(entrez_ids) == 0) next
  
  enrichment_results <- data.frame(
    PathwayID = character(),
    PathwayName = character(),
    Hits = integer(),
    Pvalue = numeric(),
    stringsAsFactors = FALSE
  )
  
  # Hypergeometric test per pathway
  for (pid in names(pathway_genes)) {
    pathway_gene_set <- pathway_genes[[pid]]
    hits <- length(intersect(entrez_ids, pathway_gene_set))
    pathway_size <- length(pathway_gene_set)
    if (hits == 0) next
    
    pval <- phyper(hits-1, pathway_size, total_genes - pathway_size,
                   length(entrez_ids), lower.tail = FALSE)
    
    enrichment_results <- rbind(enrichment_results, data.frame(
      PathwayID = pid,
      PathwayName = kegg_pathways[pid],
      Hits = hits,
      Pvalue = pval,
      stringsAsFactors = FALSE
    ))
  }
  
  # BH correction
  if (nrow(enrichment_results) > 0) {
    enrichment_results$FDR <- p.adjust(enrichment_results$Pvalue, method = "BH")
    enrichment_results$Bonferroni <- p.adjust(enrichment_results$Pvalue, method = "bonferroni")
    enrichment_results <- enrichment_results[enrichment_results$FDR <= 0.05, ]
    enrichment_results <- enrichment_results[order(enrichment_results$FDR), ]
  }
  
  module_enrichment_genes[[mod]] <- enrichment_results
  print(mod)
  print(enrichment_results)
}

# -------------------------------
# 3. Save results per EB module
# -------------------------------
for (mod in unique(eb_membership)) {
  df <- module_enrichment_genes[[mod]]
  if (nrow(df) > 0) {
    write.csv(df, paste0("EB_KEGG_enrichment_module_", mod, ".csv"), row.names = FALSE)
  }
}



library(AnnotationDbi)
library(org.Hs.eg.db)
library(GO.db)
library(ggplot2)
# -------------------------------
# 1. Prepare GO background EB
# -------------------------------
go_terms <- as.list(org.Hs.egGO2ALLEGS)
go_terms <- go_terms[!sapply(go_terms, is.null)]
go_term_info <- as.list(GOTERM)

# Background: all human genes in org.Hs.eg.db
all_genes <- keys(org.Hs.eg.db, keytype = "ENTREZID")
total_genes <- length(all_genes)

# -------------------------------
# 2. Module-level GO enrichment
# -------------------------------
eb_membership <- membership(betweenness_clusters)
module_enrichment_GO <- list()

for (mod in unique(eb_membership)) {
  
  # Genes in module
  module_genes <- names(eb_membership[eb_membership == mod])
  entrez_ids <- mapIds(org.Hs.eg.db,
                       keys = module_genes,
                       column = "ENTREZID",
                       keytype = "SYMBOL",
                       multiVals = "first")
  entrez_ids <- unique(na.omit(entrez_ids))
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
    go_gene_set <- intersect(go_terms[[go_id]], all_genes)
    hits <- length(intersect(entrez_ids, go_gene_set))
    go_size <- length(go_gene_set)
    if (hits == 0) next
    
    pval <- phyper(hits-1, go_size, total_genes-go_size,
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
  
  # Adjust p-values & keep only significant
  if (nrow(enrichment_results) > 0) {
    enrichment_results$FDR <- p.adjust(enrichment_results$Pvalue, method = "BH")
    enrichment_results$Bonferroni <- p.adjust(enrichment_results$Pvalue, method = "bonferroni")
    enrichment_results <- enrichment_results[enrichment_results$FDR <= 0.05, ]
    enrichment_results <- enrichment_results[order(enrichment_results$FDR), ]
  }
  
  # Save only if there are real hits
  if (nrow(enrichment_results) > 0 && sum(!is.na(enrichment_results$Hits)) > 0) {
    module_enrichment_GO[[mod]] <- enrichment_results
    write.csv(enrichment_results, paste0("EB_GO_enrichment_module_", mod, ".csv"), row.names = FALSE)
    
    # Dotplot top 10
    top_terms <- head(enrichment_results, 10)
    top_terms$Term <- factor(top_terms$Term, levels = rev(top_terms$Term))
    
    p <- ggplot(top_terms, aes(x=Hits, y=Term)) +
      geom_point(aes(size=Hits, color=-log10(FDR))) +
      facet_wrap(~Ontology, scales="free_y") +
      scale_color_gradient(low="blue", high="red") +
      labs(title=paste("EB GO Enrichment - Module", mod),
           x="Number of Genes", y="GO Term", color="-log10(FDR)") +
      theme_minimal(base_size = 14)
    
    ggsave(paste0("EB_GO_dotplot_module_", mod, ".png"), plot=p, width=10, height=7)
  }
}
