# install.packages("pheatmap") # instala el paquete para hacer el heatmap

library(pheatmap) # cargamos la librería para hacer el heatmap

#---------------------------------------------------------------------

# Directorio de salida para figuras (compatible desde la raíz del proyecto o desde scripts/)
fig_dir <- if (basename(getwd()) == "scripts") "../figuras" else "figuras"
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

#---------------------------------------------------------------------

#1. Importar la tabla de conteos de todos los genes

counts <- read.delim("Normalized_counts_all_genes.tabular", header = T) # tabla de counts de todos los genes

#---------------------------------------------------------------------

#2. Agregar ejemplos de genes (GO terms)

genes <- c("Ncan", "Vim", "Ptn", "Olig2", "Sox8", "Map2", "Bcan", "Marcks", "Ptprz1", "Grm5",  # neurogenesis (upregulated)
           "Dnmt3l", "Esrrb", "Zscan10", "Epop", "Lin28a", "Jarid2", "Trim6", "Ncoa3", "Zic3", "Bmp4") # ESC differentiation (downregulated)

#----------------------------------------------------------------------

#3. Filtrado de genes

counts <- subset(counts, counts$GeneID %in% genes)
gene_names <- counts$GeneID

#----------------------------------------------------------------------

#4. Construcción de la matriz de conteos (Z-score por fila, sin doble escalado)

counts_mat <- as.matrix(counts[, 2:5]) # seleccionamos las columnas 2 a 5 que contienen los counts (sin texto)
rownames(counts_mat) <- gene_names
z.mat <- t(scale(t(counts_mat), scale = TRUE, center = TRUE)) # calculamos los Z-score por gen una sola vez

#-------------------------------------------------------------------------

#5. Anotación de condiciones y paleta divergente

annotation_col <- data.frame(
  Condicion = factor(c("ESC", "ESC", "NPC", "NPC"), levels = c("ESC", "NPC"))
)
rownames(annotation_col) <- colnames(z.mat)

annotation_colors <- list(
  Condicion = c(ESC = "#5B8FA8", NPC = "#D96B8A")
)

my_palette <- colorRampPalette(c("#4A777A", "#F7F9F9", "#C85A7C"))(100)
max_abs <- max(abs(z.mat), na.rm = TRUE)
breaks <- seq(-max_abs, max_abs, length.out = 101)

#-------------------------------------------------------------------------

#6. Heatmap de DEGs

heatmap_plot <- pheatmap(
  z.mat,
  scale = "none", # evita doble escalado de Z-score
  color = my_palette,
  breaks = breaks,
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  annotation_col = annotation_col,
  annotation_colors = annotation_colors,
  main = "Heatmap de DEGs (Z-score)",
  fontsize_row = 10,
  fontsize_col = 10,
  border_color = NA
)

# Exportar a PNG en alta resolución (300 dpi)
png(
  filename = file.path(fig_dir, "heatmap_DEGs.png"),
  width = 8,
  height = 7,
  units = "in",
  res = 300
)
grid::grid.newpage()
grid::grid.draw(heatmap_plot$gtable)
dev.off()
