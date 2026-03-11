rm(list=ls())
library(Seurat)
library(ggplot2)
library(clusterProfiler)
library(AnnotationDbi)
library(org.Mm.eg.db)
library(dplyr)
library(tidytext) 
library(stringr)

mycolor <- unique(c(pal_d3('category20')(20)[-8],brewer.pal(name="Dark2", n=7), brewer.pal(name="Accent", n=7), brewer.pal(name="Set1", n=9), brewer.pal(name="Set3", n=12), brewer.pal(name="Set2", n=8), brewer.pal(name="Paired", n=5), brewer.pal(name="Paired", n=10)[7:10], brewer.pal(name="Pastel1", n=9), brewer.pal(name="Pastel2", n=7)))

subtype.integrated <- readRDS("brain.umap.cluster32.dim50.res0.7.removedoub.rds")
head(subtype.integrated@meta.data)
Idents(subtype.integrated) <- 'Cellshort'
markers <- FindAllMarkers(object = subtype.integrated,slot="data", assay="RNA")
write.csv(markers,file = "brain.integrated.markers.cellshort.res0.7.dim50.csv")
markers_filtered <- markers %>% filter(avg_log2FC > 1, p_val_adj < 0.05)

# # Convert gene symbols to ENTREZID
gene_df <- bitr(markers_filtered$gene, fromType = "SYMBOL",toType = "ENTREZID", OrgDb = org.Mm.eg.db)
gene_df$Cluster <- markers_filtered$cluster[match(gene_df$SYMBOL, markers_filtered$gene)]
gene_df <- na.omit(gene_df)

## Group ENTREZID entries by cluster
gcSample_by_ENTREZID <- split(gene_df$ENTREZID, gene_df$Cluster)
gcSample_by_ENTREZID <- gcSample_by_ENTREZID[lengths(gcSample_by_ENTREZID) > 0]

## Performing GO Enrichment Analysis Using ENTREZID
data <- compareCluster(geneCluster = gcSample_by_ENTREZID, fun = "enrichGO", keyType = "ENTREZID", OrgDb = org.Mm.eg.db, ont = "BP", pvalueCutoff = 0.05, qvalueCutoff = 0.1, readable = TRUE)

write.csv(data,file = "brain.umap.celltype_filter.GO.enrich.new.csv")

res <- data@compareClusterResult
head(res)
cell_order <- c("MG", "OL", "OPC", "AST", "EPC", "EC", "Neuron", "PC", "MAC", "NEU", "FB", "VSMC", "CPEpiC", "T", "B")

enrich_top <- res %>%
  mutate(pvalue = as.numeric(pvalue),  
         p.adjust = as.numeric(p.adjust)) %>%  
  group_by(Cluster) %>%
  slice_max(order_by = -log10(p.adjust), n = 5, with_ties = FALSE) %>%  
  ungroup() %>%
  mutate(Cluster = factor(Cluster, levels = cell_order)) %>%  
  ## Sort the Description by the adjusted p-value
  mutate(Description = reorder(Description, -log10(p.adjust))) 
write.csv(enrich_top,file = "brain.umap.celltype_filter.GO.enrich.new.top5.csv")

clusters <- levels(enrich_top$Cluster)
if (length(mycolor) < length(clusters)) {
  mycolor <- rep(mycolor, ceiling(length(clusters) / length(mycolor)))[1:length(clusters)]
}
cluster_colors <- setNames(mycolor[1:length(clusters)], clusters)
enrich_top <- enrich_top %>% mutate(Description_clean = str_remove(Description, "___.*"),geneID_trunc = sapply(str_split(geneID, "/"), function(x) paste(head(x, 5), collapse = "/")) )
#####GO Visualization###
pdf("brain.celltype.GO.filter.new.facet.pdf", width = 45, height = 27)
ggplot(enrich_top, aes(x = -log10(p.adjust), y = Description, fill = Cluster)) +
  geom_bar(stat = "identity", width = 0.6, alpha = 0.8) +
  scale_fill_manual(values = cluster_colors) +
  scale_x_continuous(expand = expansion(mult = c(0.05, 0.02))) +
  scale_y_reordered() +  
  geom_text(
    aes(x = 0.05, label = Description_clean),
    hjust = 0,
    vjust = 0.5,            
    size = 10,
    color = "black",
    
  ) +
  geom_text(
    aes(x = 0.05, label = geneID_trunc),
    hjust = 0,
    vjust = 1,            
    nudge_y = -0.35, 
    size = 7,
    color = "gray30"
  ) +
  labs(x = "-Log10(Adjusted P-value)", y = NULL, title = "") +
  facet_wrap(~ Cluster, scales = "free_y", ncol = 5) +
  theme_bw(base_size = 15) +
  theme(
    panel.background = element_rect(fill = "white"),
    axis.text.y = element_blank(),      
    axis.ticks.y = element_blank(),     
    strip.text = element_text(face = "bold", size = 20),
    axis.title.x = element_text(size = 17),
    axis.text.x = element_text(size = 17),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 20),
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),  
    panel.grid.major.y = element_blank(), 
    legend.position = "none"
  )
dev.off()
