# if (!require("BiocManager", quietly = TRUE))
#   install.packages("BiocManager")
# install.packages("rlang")
#
# BiocManager::install(c("clusterProfiler", "org.Mm.eg.db", "enrichplot", "ggplot2"))
# install.packages("dplyr") # instalación de librerías
#---------------------------------------------------------------------------------
#Lamado de librerías

library(clusterProfiler)#Paquetería para análisis de GO
library(org.Mm.eg.db)#Paquería para convertir los nombres de genes de ratón
library(enrichplot)
library(ggplot2)
library(dplyr)

#---------------------------------------------------------------------

# Directorio de salida para figuras (compatible desde la raíz del proyecto o desde scripts/)
fig_dir <- if (basename(getwd()) == "scripts") "../figuras" else "figuras"
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

#---------------------------------------------------------------------

#1. Importación de la tabla de DEGs

degs<- read.delim("DEGs_NPCvsESC.tabular", header = T)

#---------------------------------------------------------------------
#2. Selección del top 500 de genes por significancia (FDR)

top_up <- degs %>%
  filter(status == "Upregulated") %>%
  arrange(FDR) %>%
  head(500)#obtención del top 500 por FDR

top_down <- degs %>%
  filter(status == "Downregulated") %>%
  arrange(FDR) %>%
  head(500)

#---------------------------------------------------------------------

#3. Exportación de las listas de genes

write.table(top_up[1], "Top_Up_DEGs_NPCvsESC.tabular",col.names = T, row.names = F,
            quote=F, sep = "\t")
write.table(top_down[1], "Top_Down_DEGs_NPCvsESC.tabular",col.names = T, row.names = F,
            quote=F, sep = "\t")

#---------------------------------------------------------------------

#4.Extraer los genes de cada tabla

genes_down <- unique(top_down$GeneID)
genes_up <- unique(top_up$GeneID)

#5.Convertir símbolos de genes a ENTREZ ID (necesario para clusterProfiler)

entrez_down <- bitr(genes_down, fromType = "SYMBOL", 
                    toType = "ENTREZID", 
                    OrgDb = org.Mm.eg.db)$ENTREZID

entrez_up <- bitr(genes_up, fromType = "SYMBOL", 
                  toType = "ENTREZID", 
                  OrgDb = org.Mm.eg.db)$ENTREZID

#6.Análisis GO para genes down-regulados

go_down <- enrichGO(gene = entrez_down,
                    OrgDb = org.Mm.eg.db,
                    keyType = "ENTREZID",
                    ont = "BP",  # Biological Process
                    pAdjustMethod = "BH",
                    pvalueCutoff = 0.05,
                    qvalueCutoff = 0.2,
                    readable = TRUE)

#7.Análisis GO para genes up-regulados

go_up <- enrichGO(gene = entrez_up,
                  OrgDb = org.Mm.eg.db,
                  keyType = "ENTREZID",
                  ont = "BP",
                  pAdjustMethod = "BH",
                  pvalueCutoff = 0.05,
                  qvalueCutoff = 0.2,
                  readable = TRUE)
#8.Convertir resultados a data frames y añadir una columna de grupo

go_down_df <- as.data.frame(go_down)
go_down_df$Group <- "Downregulated"
go_up_df <- as.data.frame(go_up)
go_up_df$Group <- "Upregulated"

#9.Combinar ambos data frames

combined_go <- rbind(go_down_df, go_up_df)

#10.Seleccionar los top términos de cada grupo

top_terms <- combined_go %>%
  group_by(Group) %>%
  slice_min(p.adjust, n = 10) %>%
  ungroup()

#11.Dotplot combinado con facetas

combined_dotplot <- ggplot(top_terms,
                           aes(x = Group, y = reorder(Description, -log10(p.adjust)),
                               size = Count, color = -log10(p.adjust))) +
  geom_point() +
  scale_size_continuous(range = c(3, 8)) +
  scale_color_gradient(low = "#B8B8E6", high = "#1B2A4A",
                       name = "-log10(adj. p-value)") +
  labs(title = "Gene Ontology Analysis",
       x = "DEGs (NPC-ESC)",
       y = "GO Terms") +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid.major = element_line(color = "grey80"),
        strip.text = element_text(face = "bold"))

print(combined_dotplot)

ggsave(
  filename = file.path(fig_dir, "dotplot_GO_DEGs.png"),
  plot = combined_dotplot,
  width = 9,
  height = 7,
  dpi = 300
)

#12.Aplicar formato a la columna de geneID

top_terms$geneID <- gsub("([^/]+)", "\"\\1\"", top_terms$geneID)
top_terms$geneID <- gsub("/", ", ", top_terms$geneID)

#13.Exportar los resultados del análisis de GO

write.table(top_terms, file = "Gene-ontology_NPC-ESC.tabular", col.names = T,
            sep = "\t", quote = FALSE, row.names = FALSE)
