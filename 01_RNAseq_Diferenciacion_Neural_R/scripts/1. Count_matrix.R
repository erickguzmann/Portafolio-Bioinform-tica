#Establecer el directorio de trabajo: Session>Set Working Directory>Choose

#1. Cargar todas las tablas

esc1<- read.delim("ESC1_counts.tabular", header = T)
esc2<- read.delim("ESC2_counts.tabular", header = T)
npc1<- read.delim("NPC1_counts.tabular", header = T)
npc2<- read.delim("NPC2_counts.tabular", header = T)

#2. Unir todas las tablas mediante merge sucesivos

tabla_completa <- merge(esc1, esc2, by = "Geneid", all = TRUE)
tabla_completa <- merge(tabla_completa, npc1, by = "Geneid", all = TRUE)
tabla_completa <- merge(tabla_completa, npc2, by = "Geneid", all = TRUE)

#3. Renombrar las columnas para que tengan los nombres correctos

colnames(tabla_completa) <- c("GeneID", "esc1", "esc2", "npc1", "npc2")

#4. Exportar la matriz en formato tabular

write.table(tabla_completa,"Raw-counts_NPC-ESC_matrix.tabular", col.names = T, 
            row.names = F, sep = "\t")
