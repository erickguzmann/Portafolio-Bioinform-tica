# install.packages("ggplot2")  # Instalación de paqueterías
# install.packages("ggrepel")

library(ggplot2) # Carga de los paquetes
library(ggrepel)

#---------------------------------------------------------------------

# Directorio de salida para figuras (compatible desde la raíz del proyecto o desde scripts/)
fig_dir <- if (basename(getwd()) == "scripts") "../figuras" else "figuras"
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

#---------------------------------------------------------------------

#1. Importación de la tabla de edgeR

table <- read.delim("DE_genes_NPC_vs_ESC.tabular", header = T) # carga la tabla de edgeR
genes <- c("Nes", "Pax6", "Nanog", "Klf4") # ejemplos de genes que aumentan y disminuyen

#-----------------------------------------------------------------------------

#2. Identificación de genes diferencialmente expresados

table$status <- "No significativo"
table$status[table$logFC > 2 & table$FDR < 0.001] <- "Upregulated"
table$status[table$logFC < (-2) & table$FDR < 0.001] <- "Downregulated"
table$status <- factor(table$status, levels = c("Upregulated", "Downregulated", "No significativo"))

#-----------------------------------------------------------------------------

#3. Asignación de etiquetas para genes de ejemplo

table$label <- NA
table$label[table$GeneID %in% genes] <- table$GeneID[table$GeneID %in% genes]

#-----------------------------------------------------------------------------

#4. Asignación de colores

mycolors <- c(
  "Upregulated" = "#D96B8A",
  "Downregulated" = "#5B8FA8",
  "No significativo" = "#D3D3D3"
)

#-----------------------------------------------------------------------------

#5. Obtención de gráfico de Volcán

volcano_plot <- ggplot(data = table, aes(x = logFC, y = -log10(FDR), col = status, label = label)) +
  geom_point() +
  theme_classic() +
  geom_text_repel(box.padding = 0.5, max.overlaps = Inf, show.legend = FALSE) +
  scale_color_manual(values = mycolors, name = "Expresión") +
  geom_vline(xintercept = c(-2, 2), col = "purple") +
  geom_hline(yintercept = -log10(0.001), col = "purple")

print(volcano_plot)

ggsave(
  filename = file.path(fig_dir, "volcano_plot_DEGs.png"),
  plot = volcano_plot,
  width = 8,
  height = 6,
  dpi = 300
)

#-----------------------------------------------------------------------------
 #6. Exportación de la tabla de DEGs

degs<- subset(table, table$status=="Upregulated" | table$status=="Downregulated")
write.table(degs[1:7], "DEGs_NPCvsESC.tabular",col.names = T, row.names = F,
            quote=F, sep = "\t")
