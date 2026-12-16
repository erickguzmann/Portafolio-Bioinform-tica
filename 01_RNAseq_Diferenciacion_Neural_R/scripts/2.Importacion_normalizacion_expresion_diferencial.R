# if (!require("BiocManager", quietly = TRUE))
#   install.packages("BiocManager")
#
# BiocManager::install("edgeR") # Instalación de edgeR si no lo tienes instalado

library(edgeR)#llamado de la librería
#---------------------------------------------------------------------

#seleccionar directorio de trabajo:
#Session > Set Working Directory > Choose Directory

#---------------------------------------------------------------------

#Paso 1: Cargar la matriz de conteos y preparar el objeto DGEList

#Importación de tabla de conteos
count_data<- read.delim("Raw-counts_NPC-ESC_matrix.tabular", header = T)
#Renombramos la primer columna como GeneID
colnames(count_data)[1] <- "GeneID"
# Extraer matriz de conteos (excluyendo la columna GeneID)
count_matrix <- as.matrix(count_data[, -1])
rownames(count_matrix) <- count_data$GeneID  # Asignar nombres de genes

# Definir grupos (ESC y NPC)
group <- factor(c(rep("esc", 2), rep("npc", 2)))

# Crear objeto DGEList
dge <- DGEList(counts = count_matrix, group = group)

#----------------------------------------------------------------------

#2. Filtrado y normalización

# Filtrar genes de baja expresión (keep genes with at least 1 count per million in at least 3 samples)
keep <- filterByExpr(dge, min.count = 1, min.total.count = 3)
dge <- dge[keep, , keep.lib.sizes = FALSE]

# Normalización por TMM (Trimmed Mean of M-values)
dge <- calcNormFactors(dge)

#----------------------------------------------------------------------

#3. Modelo estadístico y DEA (NPC vs ESC)

# Diseño del modelo
design <- model.matrix(~ 0 + group)
colnames(design) <- levels(group)

# Estimar dispersión
dge <- estimateDisp(dge, design)

# Ajustar modelo GLM
fit <- glmQLFit(dge, design)

# Contraste NPC vs ESC
contrast <- makeContrasts(npc - esc, levels = design)
res <- glmQLFTest(fit, contrast = contrast)

# Obtener resultados (FDR = adjusted p-value)
de_genes <- topTags(res, n = Inf, adjust.method = "BH", sort.by = "PValue")$table
de_genes$GeneID <- rownames(de_genes)
de_genes <- de_genes[, c(ncol(de_genes), 1:(ncol(de_genes)-1))]
rownames(de_genes) <- NULL 

#---------------------------------------------------------------------

#4. Exportar resultados
#Tabla de genes diferencialmente expresados (NPC vs ESC)
write.table(de_genes, file = "DE_genes_NPC_vs_ESC.tabular", sep = "\t", quote = FALSE, row.names = F)

#Tabla de conteos normalizados (CPM)
normalized_counts <- cpm(dge, normalized.lib.sizes = TRUE, log = FALSE)
normalized_data <- data.frame(GeneID = rownames(normalized_counts), normalized_counts)
write.table(normalized_data, file = "Normalized_counts_all_genes.tabular", sep = "\t", quote = FALSE, row.names = FALSE)
