# install.packages("ggplot2")
# install.packages("ggrepel")

library(ggplot2)
library(ggrepel)

#-----------------------------------------------------------------------------

# Directorio de salida para figuras (compatible desde la raíz del proyecto o desde scripts/)
fig_dir <- if (basename(getwd()) == "scripts") "../figuras" else "figuras"
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

#-----------------------------------------------------------------------------
#1. Importación de la tabla de expresión diferencial

table <- read.delim("DE_genes_NPC_vs_ESC.tabular", header = T)
genes <- c("Nes", "Pax6", "Nanog", "Klf4") # ejemplos de genes que aumentan y disminuyen

#-----------------------------------------------------------------------------
#2. Filtrado de la tabla

table$status <- "No significativo"
table$status[table$logFC > 2 & table$FDR < 0.001] <- "Upregulated"
table$status[table$logFC < (-2) & table$FDR < 0.001] <- "Downregulated"
table$status <- factor(table$status, levels = c("Upregulated", "Downregulated", "No significativo"))

#-----------------------------------------------------------------------------
#3. Asignación de etiquetas de ejemplos de DEGs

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
#5. MD plot

md_plot <- ggplot(data = table, aes(x = logCPM, y = logFC, col = status, label = label)) +
  geom_point() +
  theme_classic() +
  geom_text_repel(box.padding = 0.5, max.overlaps = Inf, show.legend = FALSE) +
  scale_color_manual(values = mycolors, name = "Expresión") +
  geom_hline(yintercept = c(-2, 2), col = "green4")

print(md_plot)

ggsave(
  filename = file.path(fig_dir, "md_plot_DEGs.png"),
  plot = md_plot,
  width = 8,
  height = 6,
  dpi = 300
)
