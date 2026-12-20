# Actividad grupal. Secuenciación y ómicas de próxima generación
# Valeria Natalie Fernández, Miguel Ángel García, Marta Pacheco, María Isabel Rivero, Ricardo Vidal


# INSTALACIÓN DE LIBRERÍAS -----------------------------------------------------
# Instalación del gestor de paquetes: Bioconductor
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

# Instalación de paquetes desde Bioconductor
pkgs_bioc <- c("tximport", "DESeq2", "clusterProfiler", "org.Hs.eg.db", "ReactomePA", "enrichplot")

for (p in pkgs_bioc) {
  if (!requireNamespace(p, quietly = TRUE)) {
    BiocManager::install(p, ask = FALSE, update = FALSE)}}

# Instalación de paquetes desde CRAN
pkgs_cran <- c("ggplot2", "EnhancedVolcano", "pheatmap", "svglite")

for (p in pkgs_cran) {
  if (!requireNamespace(p, quietly = TRUE)) {
    install.packages(p)}}

# Carga de librerías
pkgs <- c(pkgs_bioc, pkgs_cran)

invisible(lapply(pkgs, library, character.only = TRUE))


# CARGA DE LOS FICHEROS DEL ANÁLISIS -------------------------------------------
# Directorio de resultados de Salmon
quant <- here::here("conteos")

# Metadatos de las muestras
metadatos <- read.csv(
  here::here("Design.csv"),
  stringsAsFactors = FALSE)

# Relación entre identificadores de transcritos y genes
tx2gene <- read.delim(
  here::here("Transcrito_a_Gen.tsv"),
  stringsAsFactors = FALSE)


# DEPURACIÓN DE LA MATRIZ DE METADATOS -----------------------------------------
# Conservar las muestras del estudio: Obesos2 (Marge, Patty, Selma) y Normopeso (Bart, Lisa, Maggie)
metadatos <- metadatos[c(3:8), ]

# Renombrar las filas para hacerlas coincidir con su muestra correspondiente
rownames(metadatos) <- metadatos$Sample

# Elminiar columna con el nombre de la muestra. Información redundante
metadatos <- metadatos[, -1]

# Factorizar y renombrar los niveles de la condición de estudio
metadatos$Condition <- factor(metadatos$Condition,
                              levels = c("Sobrepeso/Obeso2", "Normopeso"),
                              labels = c("Obeso2", "Normopeso"))

# Factorizar la condición Sexo. Posible interés posterior
metadatos$Sexo <- factor(metadatos$Sexo)

# Comprobar matriz de metadatos
head(metadatos)


# OBTENCIÓN DE LA MATRIZ DE CONTEO CON TXIMPORT --------------------------------
# Identificar cada matriz de conteos
files <- file.path(quant, paste0(rownames(metadatos), "_quant.sf"))
names(files) <- rownames(metadatos)

# Comprobar que la asignación es correcta
files

# Renombrar variables de la relación tránscrito a gen
colnames(tx2gene) <- c("transcript", "gene")

# Comprobación
head(tx2gene)

# EJECUCIÓN DE TXIMPORT
# La opción countsFromAbundance="lengthScaledTPM"
# convierte las abundancias TPM en estimaciones de conteos escaladas por longitud
# Así se evita el uso de factores de corrección en DESeq2
txi <- tximport(files, type = "salmon", tx2gene = tx2gene, countsFromAbundance = "lengthScaledTPM")

# transcripts missing from tx2gene: 1
# Hay un tránscrito que no está asociado a ningún gen en la tabla

# Obtener los transcritos presentes en Salmon
tx_salmon <- read.delim(files[1])$Name

# Identificar los que no aparecen en tx2gene
missing_tx <- setdiff(tx_salmon, tx2gene$transcript)

missing_tx # missing_tx = XR_007068865.1

# En NCBI Gene se compruba el gen al que corresponde: ADCY3
# Añadir correspondencia XR_007068865.1 a gen ADCY3 en tx2gene
tx2gene <- rbind(tx2gene, data.frame(transcript = "XR_007068865.1", gene = "ADCY3"))


# Se vuelve a ejecutar tximport
txi <- tximport(files, type = "salmon", tx2gene = tx2gene, countsFromAbundance = "lengthScaledTPM")

# Comprobación del archivo resultante
names(txi)
head(txi$counts)

# Depuración de la matriz de conteo
# Genes que no se han expresado en ninguno de los individuos
cat("Genes con 0 conteos en todas las muestras:", 
    sum(rowSums(txi$counts) == 0), "\n")

# Genes expresados por cada individuo. Este estudio simulado consta de 37 genes en total
colSums(txi$counts > 0)


# ANÁLISIS DE EXPRESIÓN DIFERENCIAL CON DESeq2 ---------------------------------
# Se utiliza la función específica para conteos obtenidos con tximport
dds <- DESeqDataSetFromTximport(txi = txi, colData = metadatos, design = ~Condition)

# Filtrado de los genes con menos de 10 conteos en al menos 3 muestras. No se elimina ningún gen
n_antes <- nrow(dds)
dds <- dds[rowSums(counts(dds) > 10) >= 3, ]
cat("Genes antes del filtro:", n_antes, "| después:", nrow(dds), "\n")

# Corrección usando la varianza. Función específica para conjuntos pequeños
vsd <- varianceStabilizingTransformation(dds, blind = TRUE)

# Análisis de componentes principales
pca_data <- plotPCA(vsd, intgroup = "Condition", ntop = 37, returnData = TRUE)
pct_var <- round(100 * attr(pca_data, "percentVar"), 1)
pca_data

#ggplot(pca_data, aes(PC1, PC2, colour = Condition, label = name)) +
  #geom_point(size = 3) +
  #geom_text(vjust = -1, size = 3, show.legend = FALSE) +
  #xlab(paste0("PC1: ", pct_var[1], "% varianza")) +
  #ylab(paste0("PC2: ", pct_var[2], "% varianza")) +
  #ggtitle("PCA (VST, 500 genes más variables)")

cat("% varianza PC1 y PC2 de los 37 genes:", pct_var[1], pct_var[2], "\n")

# Ejemplo de figura PCA
paleta <- c("Obeso2" = "#D55E00", "Normopeso" = "#0072B2")

p_pca <- ggplot(pca_data, aes(PC1, PC2, colour = Condition, label = name)) +
  geom_point(size = 4.5, alpha = 0.95) +
  geom_text(vjust = -1.2, size = 4, fontface = "bold", show.legend = FALSE) +
  scale_colour_manual(values = paleta) +
  coord_cartesian(xlim = c(-2, 2), ylim = c(-2, 2)) +
  labs(
    title = "Análisis de componentes principales",
    subtitle = "Corrección de varianza con transformación VST · 37 genes",
    x = paste0("PC1 (", pct_var[1], " % de varianza)"),
    y = paste0("PC2 (", pct_var[2], " % de varianza)"),
    colour = "Condición") +
  theme_classic(base_size = 14, base_family = "sans") +
  theme(plot.title = element_text(size = 20, face = "bold", hjust = 0.5),
        plot.subtitle = element_text(size = 14, hjust = 0.5, colour = "grey30"),
        axis.title = element_text(size = 16, face = "bold"),
        axis.text = element_text(size = 13, colour = "black"),
        axis.line = element_line(linewidth = 0.8),
        axis.ticks = element_line(linewidth = 0.8),
        legend.title = element_text(size = 14, face = "bold"),
        legend.text = element_text(size = 13),
        legend.position = "bottom",
        plot.margin = margin(15, 20, 15, 15))

p_pca

# Exportar visualización PCA como .svg
#ggsave(
  #filename = "PCA_poster.svg",
  #plot = p_pca,
  #device = svglite,
  #width = 18,
  #height = 18,
  #units = "cm")

# Ejecución de DESeq2. Como el set de genes es bajo se usa un ajuste local
dds <- DESeq(dds, fitType = "local")

# Se extraen los resultados específicos comparando las condiciones de diseño (alpha = 0.00005)
res = results(dds, contrast=c("Condition", "Obeso2", "Normopeso"), alpha=1e-5)

# Con un alpha = 0.00005 solo se obtiene un gen diferencialmente expresado
summary(res) 

# Con un valor menos estricto (alpha = 0.05) se obtienen ocho genes DEGs
res = results(dds, contrast=c("Condition", "Obeso2", "Normopeso"), alpha=5e-2)
summary(res)

# Histograma de p-valores: el primer bin corresponde con los 8 DEGs
hist(res$pvalue, breaks = 20, main = "Distribución de p-valores", xlab = "p-valor")


# Tabla de resultados con símbolos
res_df <- as.data.frame(res)
res_df$Gene.ID   <- rownames(res_df)
head(res_df)

# Genes outliers
cat("Genes con padj = NA (filtrado independiente/outliers):", sum(is.na(res_df$padj)), "\n")

# Genes diferencialmente expresados, en base a un umbral de padj = 0.05 y LFC = 0.7
deg <- res_df[which(res_df$padj < 0.05 & abs(res_df$log2FoldChange) > 0.7), ]
n_up   <- sum(deg$log2FoldChange > 0)
n_down <- sum(deg$log2FoldChange < 0)
cat("DEGs totales:", nrow(deg), "| sobreexpresados:", n_up, "| infraexpresados:", n_down, "\n")

res_ordered <- res_df[order(res_df$padj, -abs(res_df$log2FoldChange)), ]
topN <- head(res_ordered, 10)
topN[, c("Gene.ID", "baseMean", "log2FoldChange", "padj")]
cat("Gen con menor padj:", topN$Gene.ID[1], "| log2FC =", topN$log2FoldChange[1],
    "| padj =", topN$padj[1], "\n")
cat("De los", 10, "top, sobreexpresados:", sum(topN$log2FoldChange > 0), "\n")

# Listado con los ocho primeros DEGs
cat("Los ocho genes diferencialmente expresados con menor padj:", topN$Gene.ID[1:8])


# VISUALIZACIÓN: MA plot, Volcano plot, Heatmap ---------------------------
# MA plot
plotMA(res)

# Volcano plot
vol <- res_df[!is.na(res_df$padj), ]
vol$categoria <- "NS"
vol$categoria[vol$padj < 0.05 & vol$log2FoldChange >  0.7] <- "Up"
vol$categoria[vol$padj < 0.05 & vol$log2FoldChange < -0.7] <- "Down"
ggplot(vol, aes(log2FoldChange, -log10(padj), colour = categoria)) +
  geom_point(alpha = 0.5) +
  scale_colour_manual(values = c(Down = "blue", NS = "grey70", Up = "red")) +
  geom_vline(xintercept = c(-0.75, 0.75), linetype = 2) +
  geom_hline(yintercept = -log10(0.05), linetype = 2) +
  ggtitle(paste("Obeso2 vs Normopeso"))

# Enhanced Volcano plot
EnhancedVolcano(res_df, lab = res_df$Gene.ID, x = 'log2FoldChange', y = 'padj',
                pCutoff = 0.05, FCcutoff = 0.7, labSize = 2, axisLabSize = 10,
                col = c('grey70', 'blue', 'red', 'red'),
                pointSize = 2, colAlpha = 0.5,
                cutoffLineType = 'longdash', cutoffLineCol = 'black', cutoffLineWidth = 0.5,
                title = 'Obeso2 vs Normopeso', subtitle = NULL, legendPosition = 'none', 
                xlim = c(-1, 1.5), ylim = c(0, 10),)

# Heatmap
mat_deg <- t(scale(t(assay(vsd)[deg$Gene.ID, ]))) # Escala y transpone la matriz
mat_deg <- mat_deg[complete.cases(mat_deg), ] # elimina genes sin varianza (NaN)

pheatmap(mat_deg, show_rownames = TRUE,
         annotation_col = as.data.frame(colData(dds)["Condition"]),
         color = colorRampPalette(c("blue", "white", "red"))(50),
         main = "DEGs")


# ANÁLISIS DE ENRIQUECIMIENTO --------------------------------------------------
#  Se mapean usando los símbolos génicos y ENTREZ
map <- bitr(rownames(dds), fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)

# Warning in bitr: 2.7% of input gene IDs are fail to map...

# Número de genes con equivalencia en ENTREZID
nrow(map) # KIAA1109 no se ha mapeado. Es porque su nombre actual es BLTP1

# Obtener el ENTREZID del gen que falta
bitr("BLTP1", fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)

# Añadir el dato a map
map <- rbind(map[1:16, ], 
             data.frame(SYMBOL = "KIAA1109", ENTREZID = "84162"), 
             map[17:nrow(map), ])

nrow(map) # Ahora se contemplan los 37 genes del análisis

# Dataframe con el gen, fold change y padj
genes_df <- unique(data.frame(symbol = res_df$Gene.ID,
                              log2FC = res_df$log2FoldChange,
                              padj = res_df$padj,
                              stringsAsFactors = FALSE))

# DEGs que están bien mapeados con la base de datos
universe_entrez <- unique(map$ENTREZID)
deg_entrez      <- unique(map$ENTREZID[map$SYMBOL %in% deg$Gene.ID])

length(deg_entrez) # Los ocho se han encontrado

# Se realiza el ORA con GO (Biological Process)
# Como el conjunto de 37 genes del experimento es pequeño se han evaluado los 8 DEGs contra todo el genoma de Homo sapiens
ego_bp <- enrichGO(gene = deg_entrez,
                   #universe = universe_entrez,   # Utilizar el genoma completo como universo
                   OrgDb = org.Hs.eg.db, keyType = "ENTREZID",
                   ont = "BP", # BP (proceso biológico), MF (función molecular), CC (componente celular)
                   pAdjustMethod = "BH",
                   pvalueCutoff = 0.005,
                   qvalueCutoff = 0.005,
                   minGSSize = 10, maxGSSize = 100,
                   readable = TRUE)

ego_df <- as.data.frame(ego_bp)
nrow(ego_df) # nº de términos significativos
head(ego_df[, c("ID", "Description", "GeneRatio", "Count", "p.adjust")]) # el primero es el principal

# Dotplot
dotplot(ego_bp, showCategory = 10) + ggtitle("GO:BP enrichment (ORA)") + theme(axis.text.y=element_text(size=8))

# Red de interacción
ego_bp_symbol <- setReadable(ego_bp, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")
cnetplot(ego_bp_symbol, showCategory = 6)


## Realizamos ORA con Reactome
e_reactome <- enrichPathway(gene = deg_entrez,
                            organism = "human",
                            pvalueCutoff = 0.05,
                            pAdjustMethod = "BH",
                            # universe = universe_entrez,
                            minGSSize = 10,
                            qvalueCutoff = 0.05)


e_reactome_df <- as.data.frame(e_reactome)
nrow(e_reactome_df) # nº de términos significativos
head(e_reactome_df[, c("ID", "Description", "GeneRatio", "Count", "p.adjust")]) # el primero es el principal

# Dotplot
dotplot(e_reactome, showCategory = 10) + ggtitle("Reactome enrichment (ORA)") + theme(axis.text.y=element_text(size=6))

# Red de interacción
e_reactome_symbol <- setReadable(e_reactome, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")
cnetplot(e_reactome_symbol, showCategory = 6)
