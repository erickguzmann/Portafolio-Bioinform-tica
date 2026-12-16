<div align="center">

# Portafolio de Bioinformática | Bioinformatics Portfolio

### Mtra. Fernanda Laila Guzmán Gallardo
**Bióloga y Científica Biomédica especializada en Bioinformática, RNA-seq y Epigenómica**  
*Biologist & Biomedical Scientist specializing in Bioinformatics, RNA-seq, and Epigenomics*

<p>
  <a href="#español">🇪🇸 Versión en Español</a> •
  <a href="#english">🇬🇧 English Version</a> •
  <a href="#paquetes-de-servicios">💼 Servicios / Services</a> •
  <a href="mailto:gottesman27@outlook.com?subject=Cotizaci%C3%B3n%20de%20Servicios%20de%20Bioinform%C3%A1tica">✉️ Contacto / Contact</a>
</p>

![R](https://img.shields.io/badge/R-Bioconductor-1B2A4A?style=flat-square&logo=r&logoColor=white)
![Python](https://img.shields.io/badge/Python-Transcriptomics-1B2A4A?style=flat-square&logo=python&logoColor=white)
![Galaxy](https://img.shields.io/badge/Galaxy-Epigenomics-A3C1AD?style=flat-square&logoColor=1B2A4A)
![RNA-seq](https://img.shields.io/badge/RNA--seq-edgeR%20%7C%20clusterProfiler-C3B1E1?style=flat-square)
![ATAC-seq & ChIP-seq](https://img.shields.io/badge/Epigenomics-ATAC--seq%20%7C%20ChIP--seq-1B2A4A?style=flat-square)

</div>

---

<a id="español"></a>
## 🇪🇸 Español

### Perfil Profesional

Soy la **Mtra. Fernanda Laila Guzmán Gallardo**, Bióloga y Científica Biomédica especializada en **Bioinformática, Transcriptómica (RNA-seq) y Epigenómica (ATAC-seq / ChIP-seq)**. Diseño flujos de análisis reproducibles desde el control de calidad de datos crudos de secuenciación masiva (NGS) hasta la interpretación funcional y la generación de figuras con calidad de publicación en **R**, **Python** y **Galaxy**.

---

### Proyectos Destacados

#### 1. RNA-seq en Diferenciación Neural (ESC vs. NPC) — R & Bioconductor
📁 [`01_RNAseq_Diferenciacion_Neural_R/`](01_RNAseq_Diferenciacion_Neural_R/scripts/)

Análisis transcriptómico completo de la diferenciación de células madre embrionarias murinas (**ESC**) hacia células progenitoras neurales (**NPC**): construcción de la matriz de conteos crudos, filtrado de baja expresión, normalización TMM y modelado GLM cuasi-verosimilitud en `edgeR`, visualización con Volcano Plot, MD-Plot y Heatmap de Z-scores, y enriquecimiento funcional de Gene Ontology (Biological Process) con `clusterProfiler`.

- **Scripts reproducibles**: `1. Count_matrix.R` a `6.Heatmap_DEGs.R`
- **Hallazgos clave**: sobreexpresión de marcadores neurales (`Nes`, `Pax6`, `Olig2`, `Sox8`, `Map2`, `Vim`) y enriquecimiento en neurogénesis, gliogénesis y organización sináptica; represión de factores de pluripotencia (`Nanog`, `Klf4`, `Esrrb`, `Dnmt3l`, `Zic3`).

| Volcano Plot (DEGs NPC vs. ESC) | MD-Plot (Expresión vs. Cambio) |
| :---: | :---: |
| ![Volcano Plot DEGs](01_RNAseq_Diferenciacion_Neural_R/figuras/volcano_plot_DEGs.png) | ![MD Plot DEGs](01_RNAseq_Diferenciacion_Neural_R/figuras/md_plot_DEGs.png) |

| Enriquecimiento Gene Ontology (GO BP) | Heatmap de Expresión (Z-score) |
| :---: | :---: |
| ![Dotplot GO](01_RNAseq_Diferenciacion_Neural_R/figuras/dotplot_GO_DEGs.png) | ![Heatmap DEGs](01_RNAseq_Diferenciacion_Neural_R/figuras/heatmap_DEGs.png) |

---

#### 2. Transcriptómica Renal en Nefropatía Diabética (GSE142025) — Python
📁 [`02_Transcriptomica_Renal_Python/`](02_Transcriptomica_Renal_Python/notebook/An%C3%A1lisis_Transcript%C3%B3mico%20modulo%204.ipynb)

Análisis transcriptómico comparativo en tejido renal humano (cohorte pública **GSE142025**) entre muestras **Control**, **Nefropatía Diabética Temprana (`Early_DN`)** y **Nefropatía Diabética Avanzada (`Advanced_DN`)**. Incluye transformación $\log_2$, análisis de componentes principales (PCA), pruebas diferenciales con corrección FDR (Benjamini-Hochberg), visualización de Volcano Plots, Heatmap con Z-score y exploración funcional de rutas KEGG en DAVID.

- **Stack**: `pandas`, `numpy`, `scipy`, `statsmodels`, `scikit-learn`, `matplotlib`, `seaborn`
- **Hallazgos clave**: progresión transcriptómica marcada con **24 DEGs** en etapa temprana (5 sobreexpresados, 19 subexpresados) frente a **164 DEGs** en etapa avanzada (102 sobreexpresados, 62 subexpresados), evidenciando remodelación inflamatoria y alteración molecular progresiva del tejido renal.

| PCA de Muestras Renales | Volcano Plot: Control vs. Early DN |
| :---: | :---: |
| ![PCA Muestras](02_Transcriptomica_Renal_Python/figuras/pca_muestras.png) | ![Volcano Early DN](02_Transcriptomica_Renal_Python/figuras/volcano_Control_vs_Early_DN.png) |

| Volcano Plot: Control vs. Advanced DN | Heatmap Z-score (Advanced DN) |
| :---: | :---: |
| ![Volcano Advanced DN](02_Transcriptomica_Renal_Python/figuras/volcano_Control_vs_Advanced_DN.png) | ![Heatmap Advanced DN](02_Transcriptomica_Renal_Python/figuras/heatmap_zscore_Advanced_DN.png) |

---

#### 3. Epigenómica de la Diferenciación Eritroide (PRJNA542481) — Galaxy, R & UCSC
📁 [`03_Epigenomica_Eritroide_Galaxy/`](03_Epigenomica_Eritroide_Galaxy/workflow/Galaxy-Workflow-Workflow_FERNANDA_from_history__ChIP_GATA1_EPrec_.ga)

Integración multi-ómica de **ATAC-seq** (progenitores hematopoyéticos humanos en día 0 vs. día 12, genoma **GRCh37/hg19**) y **ChIP-seq** (**GATA1**, **H3K27ac** y **H3K27me3** en D12). El flujo automatizado en Galaxy abarca control de calidad (`FastQC` / `MultiQC`), alineamiento (`Bowtie2`), filtrado BAM, llamado de picos (`MACS2`), cobertura bigWig (`bamCoverage`), perfiles/heatmaps (`computeMatrix` / `plotHeatmap`), accesibilidad diferencial (`DiffBind`), anotación genómica (`ChIPseeker`), enriquecimiento GO (`g:Profiler`) e inspección en **UCSC Genome Browser**.

- **Hallazgos clave**: ganancia coordinada de accesibilidad cromatínica en D12 acompañada de unión de **GATA1** y enriquecimiento de la marca activa **H3K27ac** en promotores/regiones reguladoras de genes eritroides clave como **`SLC4A1`** y **`KLF1`**, junto con enriquecimiento funcional en metabolismo del grupo hemo y complejos de membrana eritroide.

| Perfiles y Heatmap ATAC-seq (D0 vs. D12) | Volcano Plot de Accesibilidad (DiffBind) |
| :---: | :---: |
| ![ATAC-seq Perfiles](03_Epigenomica_Eritroide_Galaxy/figuras/atac_seq_perfiles_heatmap.png) | ![Volcano Accesibilidad](03_Epigenomica_Eritroide_Galaxy/figuras/volcano_accesibilidad_D12_vs_D0.png) |

| Perfiles ChIP-seq (GATA1, H3K27ac, H3K27me3) | Enriquecimiento GO (Sitios Gained ATAC) |
| :---: | :---: |
| ![ChIP-seq Heatmap](03_Epigenomica_Eritroide_Galaxy/figuras/chip_seq_GATA1_H3K27ac_H3K27me3_heatmap.png) | ![GO Gained ATAC](03_Epigenomica_Eritroide_Galaxy/figuras/go_enrichment_gained_ATAC.png) |

| Integración UCSC: Locus `SLC4A1` (chr17) | Integración UCSC: Locus `KLF1` (chr19) |
| :---: | :---: |
| ![UCSC SLC4A1](03_Epigenomica_Eritroide_Galaxy/figuras/ucsc_SLC4A1_ATAC_ChIP.png) | ![UCSC KLF1](03_Epigenomica_Eritroide_Galaxy/figuras/ucsc_KLF1_ATAC_ChIP.png) |

---

<a id="paquetes-de-servicios"></a>
### Paquetes de Servicios de Bioinformática

| Paquete | Alcance y Metodología | Entregables | Ideal para |
| :--- | :--- | :--- | :--- |
| **1. Control de Calidad NGS** | Evaluación de lecturas crudas (`FastQC`, `MultiQC`), limpieza/filtrado de adaptadores y baja calidad, alineamiento de referencia (`Bowtie2`/`STAR`), métricas de duplicación y cobertura. | Reporte consolidado interactivo (`MultiQC`), resumen ejecutivo de métricas QC, lecturas/alineamientos filtrados y recomendaciones técnicas. | Laboratorios que acaban de recibir archivos FASTQ y requieren validar la calidad antes de invertir en análisis avanzados. |
| **2. RNA-seq Diferencial Completo** | Construcción de matriz de conteos, filtrado y normalización (TMM/CPM), análisis de expresión diferencial (`edgeR`/`DESeq2` o Python), PCA, Volcano Plot, MD-Plot, Heatmap Z-score y enriquecimiento funcional (GO/KEGG). | Tablas completas de DEGs con FDR, figuras listas para publicación (PNG/PDF 300 dpi), scripts reproducibles (R/Python) e interpretación biológica escrita. | Proyectos de investigación biomédica, tesis de posgrado y manuscritos científicos que requieren análisis transcriptómico integral. |
| **3. Análisis Epigenómico** | Flujo completo para **ATAC-seq** y/o **ChIP-seq**: filtrado BAM, llamado de picos (`MACS2`), accesibilidad/unión diferencial (`DiffBind`), pistas bigWig y mapas de calor (`deepTools`), anotación (`ChIPseeker`), análisis de motivos, GO y pistas integradas en UCSC Genome Browser. | Workflow reproducible (Galaxy/R), tablas de picos anotados, perfiles/heatmaps en alta resolución, vistas de loci en UCSC y reporte de interpretación regulatoria. | Estudios de regulación transcripcional, remodelación de cromatina, diferenciación celular e integración multi-ómica. |

📩 **¿Necesitas una cotización personalizada?** Escríbeme a **[gottesman27@outlook.com](mailto:gottesman27@outlook.com?subject=Cotizaci%C3%B3n%20de%20Servicios%20de%20Bioinform%C3%A1tica)**.

---

<a id="english"></a>
## 🇬🇧 English

### Professional Profile

I am **M.Sc. Fernanda Laila Guzmán Gallardo**, a Biologist and Biomedical Scientist specializing in **Bioinformatics, Transcriptomics (RNA-seq), and Epigenomics (ATAC-seq / ChIP-seq)**. I build reproducible bioinformatics pipelines spanning raw NGS quality control, statistical modeling, functional enrichment, and publication-grade data visualization in **R**, **Python**, and **Galaxy**.

---

### Featured Projects

#### 1. Neural Differentiation RNA-seq (ESC vs. NPC) — R & Bioconductor
📁 [`01_RNAseq_Diferenciacion_Neural_R/`](01_RNAseq_Diferenciacion_Neural_R/scripts/)

End-to-end differential expression analysis comparing murine embryonic stem cells (**ESC**) and neural progenitor cells (**NPC**): raw count matrix assembly, low-expression filtering, TMM normalization, quasi-likelihood GLM testing in `edgeR`, Volcano/MD/Z-score Heatmap visualizations, and Gene Ontology (Biological Process) enrichment via `clusterProfiler`.

- **Key findings**: strong upregulation of neural lineage markers (`Nes`, `Pax6`, `Olig2`, `Sox8`, `Map2`, `Vim`) enriched in neurogenesis, gliogenesis, and synapse organization, alongside repression of pluripotency genes (`Nanog`, `Klf4`, `Esrrb`, `Dnmt3l`, `Zic3`).

#### 2. Renal Transcriptomics in Diabetic Nephropathy (GSE142025) — Python
📁 [`02_Transcriptomica_Renal_Python/`](02_Transcriptomica_Renal_Python/notebook/An%C3%A1lisis_Transcript%C3%B3mico%20modulo%204.ipynb)

Comparative transcriptomic analysis of human kidney tissue (**GSE142025**) across **Control**, **Early Diabetic Nephropathy (`Early_DN`)**, and **Advanced Diabetic Nephropathy (`Advanced_DN`)**. Includes $\log_2$ transformation, PCA clustering, FDR-adjusted differential expression testing, Volcano plots, Z-score heatmaps, and DAVID/KEGG functional pathway exploration.

- **Key findings**: progressive molecular remodeling from **24 DEGs** in early disease (5 up, 19 down) to **164 DEGs** in advanced nephropathy (102 up, 62 down), highlighting inflammatory and cytokine signaling pathways.

#### 3. Erythroid Differentiation Epigenomics (PRJNA542481) — Galaxy, R & UCSC
📁 [`03_Epigenomica_Eritroide_Galaxy/`](03_Epigenomica_Eritroide_Galaxy/workflow/Galaxy-Workflow-Workflow_FERNANDA_from_history__ChIP_GATA1_EPrec_.ga)

Multi-omic integration of **ATAC-seq** (human HSPCs at Day 0 vs. Day 12, **GRCh37/hg19**) with **ChIP-seq** profiles (**GATA1**, **H3K27ac**, and **H3K27me3** at D12). Built as a reproducible Galaxy workflow (`FastQC`, `MultiQC`, `Bowtie2`, `MACS2`, `bamCoverage`, `computeMatrix`, `plotHeatmap`) paired with `DiffBind`, `ChIPseeker`, `g:Profiler`, and **UCSC Genome Browser** locus tracks.

- **Key findings**: chromatin opening at D12 co-localizes with **GATA1** occupancy and active **H3K27ac** enrichment at key erythroid loci (**`SLC4A1`** and **`KLF1`**), with functional enrichment in heme metabolism and erythroid membrane complexes.

---

### Bioinformatics Service Packages

| Package | Scope & Methodology | Deliverables | Best For |
| :--- | :--- | :--- | :--- |
| **1. NGS Quality Control** | Raw read QC (`FastQC`, `MultiQC`), adapter/quality filtering, reference alignment (`Bowtie2`/`STAR`), duplication and coverage diagnostics. | Consolidated interactive `MultiQC` report, executive QC summary, filtered reads/alignments, and actionable next-step recommendations. | Research teams receiving fresh FASTQ files who need reliable quality verification prior to downstream analysis. |
| **2. Full Differential RNA-seq Analysis** | Count matrix construction, TMM/CPM normalization, differential expression (`edgeR`/`DESeq2` or Python), PCA, Volcano, MD-Plot, Z-score Heatmap, and GO/KEGG functional enrichment. | Annotated DEG tables with FDR values, publication-ready 300 dpi figures, reproducible R/Python scripts, and written biological interpretation. | Biomedical research groups, graduate theses, and peer-reviewed manuscripts requiring complete transcriptomic workflows. |
| **3. Epigenomics Analysis** | Complete **ATAC-seq** and/or **ChIP-seq** pipeline: BAM filtering, `MACS2` peak calling, `DiffBind` differential accessibility, `deepTools` signal heatmaps, `ChIPseeker` annotation, motif/GO analysis, and UCSC Genome Browser tracks. | Reproducible Galaxy/R workflow, annotated peak tables, high-resolution signal profiles and heatmaps, UCSC locus figures, and regulatory summary report. | Chromatin remodeling, transcription factor binding, differentiation, and multi-omic regulation studies. |

---

### Contacto / Contact

- **Correo / Email**: [gottesman27@outlook.com](mailto:gottesman27@outlook.com?subject=Cotizaci%C3%B3n%20de%20Servicios%20de%20Bioinform%C3%A1tica)
- **Sitio Web / GitHub Pages**: abre [`index.html`](index.html) o activa GitHub Pages en la rama principal del repositorio.
