# BiocManager::install("tximport")
# BiocManager::install("tximportData")

library(DESeq2)
library(ggplot2)
library(tximport)
library(readr)

quant <- c("C:/Users/ricar/Desktop/master_bioinformatica/Asignaturas/Secuenciacion_y_Omicas_de_Proxima_Generacion/Actividad_2/mubio03_act2/TallerGrupal_Ficheros/Conteos_Miguel")
quant

metadatos <- read.csv("C:/Users/ricar/Desktop/master_bioinformatica/Asignaturas/Secuenciacion_y_Omicas_de_Proxima_Generacion/Actividad_2/mubio03_act2/TallerGrupal_Ficheros/Design.csv")
metadatos

tx2gene <- read.delim("C:/Users/ricar/Desktop/master_bioinformatica/Asignaturas/Secuenciacion_y_Omicas_de_Proxima_Generacion/Actividad_2/mubio03_act2/TallerGrupal_Ficheros/Transcrito_a_Gen.tsv")
tx2gene

##### AGRUPAR LECTURAS DE TRÁNSCRITOS A GENES CON TXIMPORT
colnames(tx2gene) <- c("transcript", "gene")
tx2gene

##### CUANTIFICACIÓN CON GENES
metadatos <- metadatos[c(3:8), ]
rownames(metadatos) <- metadatos$Sample
metadatos <- metadatos[, -1]
metadatos$Condition <- factor(metadatos$Condition,
                              levels = c("Sobrepeso/Obeso2", "Normopeso"),
                              labels = c("Obeso2", "Normopeso"))
metadatos$Sexo <- factor(metadatos$Sexo)
metadatos

files <- file.path(quant, paste0(rownames(metadatos), "_quant.sf"))
names(files) <- rownames(metadatos)
files

txi <- tximport(files, type = "salmon", tx2gene = tx2gene, countsFromAbundance = "lengthScaledTPM") # Posibilidad de usar countsFromAbundance="lengthScaledTPM"
names(txi)
head(txi$counts)

### Hay 1 tránscrito no asignado a su gen porque no aparece en tx2gene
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

##### ANÁLISIS DE EXPRESIÓN DIFERENCIAL CON DESeq2
dds <- DESeqDataSetFromTximport(txi, metadatos, ~Condition)

# Filtramos genes con bajo conteo (menos de 10 conteos), en al menos 3 muestras, para mejorar la calidad del análisis
n_antes <- nrow(dds)
dds <- dds[rowSums(counts(dds) > 10) >= 3, ]
cat("Genes antes del filtro:", n_antes, "| después:", nrow(dds), "\n")

# Transformación VST (blind = TRUE para QC sin sesgo por el diseño)
# Nota: vst() requiere >1000 genes; si hay menos, usar varianceStabilizingTransformation()
vsd <- varianceStabilizingTransformation(dds, blind = TRUE)

# Mejora de gráficos
# install.packages("ggrepel")
library(ggrepel)

# PCA
pca_data <- plotPCA(vsd, intgroup = "Condition", ntop = 37, returnData = TRUE)
pct_var <- round(100 * attr(pca_data, "percentVar"), 1)
pca_data
ggplot(pca_data, aes(PC1, PC2, colour = Condition, label = name)) +
  geom_point(size = 3) +
  geom_text(vjust = -1, size = 3, show.legend = FALSE) +
  xlab(paste0("PC1: ", pct_var[1], "% varianza")) +
  ylab(paste0("PC2: ", pct_var[2], "% varianza")) +
  ggtitle("PCA (VST)") +
cat("% varianza PC1:", pct_var[1], "\n")

# Comparación: % de varianza usando TODOS los genes (suele ser menor que con 500)
pc_all <- prcomp(t(assay(vsd)))
round(100 * summary(pc_all)$importance[2, 1:min(3, ncol(vsd))], 1)


# Ejecutamos DESeq2
dds <- DESeq(dds, fitType = "mean")

# Extraemos la información de los resultados específicos comparando las condiciones del diseño
res = results(dds, contrast=c("Condition", "Obeso2", "Normopeso"), alpha=5e-2) 
# ALFA = 0.05 = 0.5 %. Valor menos estricto, salen ocho genes DEGs

# El valor alpha es el umbral de significancia para los valores ajustados de padj. 
# Representa la tasa máxima aceptable de falsos positivos (Error tipo I). 
# En este caso establecemos un umbral de 0.001% para considerar un gen como significativamente diferencial, útil para datos de alta calidad o alta dimensionalidad (decenas de miles de genes a analizar, por lo que un umbral más bajo reduce el riesgo de detectar genes "falsos positivos" debido a la cantidad de pruebas realizadas)
res
summary(res)

### Explicación de los resultados ###

# * baseMean: Promedio de conteo normalizado para un gen en todas las muestras, sin considerar el diseño experimental. Sirve como una medida básica de expresión general

# * log2FoldChange: Cambio relativo en la expresión entre las dos condiciones comparadas. Un valor positivo significa que hay mayor expresión en la condición de interés, mientras un valor negativo refleja menor expresión

# * lfcSE: Error estándar del log2FoldChange. Muestra variabilidad esperada del cambio relativo estimado

# * stat: Estadístico de prueba usado para evaluar la hipótesis nula (que no hay diferencia en la expresión). Es el cociente entre el log2FoldChange y su error estándar.

# * pvalue: Representa la probabilidad de observar un efecto tan extremo como el estimado, suponiendo que la hipótesis nula sea verdadera

# * padj: Valor p ajustado para múltiples comparaciones. Este valor es crucial para determinar qué genes son diferencialmetne expresados, ya que controla la tasa de falsos descubrimientos (FDR)


## Cómo se puede filtrar más los resultados

### a. Filtrar genes con baja expresión
### b. Ajustar el valor de alpha
### c. Cambiar el umbral de log2FoldChange


# Otros ejemplos de fórmula de diseño:
# - https://www.ebi.ac.uk/gxa/experiments/E-MTAB-8031/Results
#     * RNA-seq sobre tumores pulmonares
#     * Variables:
#         1. Location: células tumorales o tejido normal cercano
#         2. Sex
#     * Formula = ~sex + location
#
# - https://www.ebi.ac.uk/gxa/experiments/E-MTAB-10041/Results
#     * RNA-seq en células de colon de ratón
#     * Variables:
#         1. Compound: medicamento contra el cancer o no
#         2. Genotype: ratón wildtype y otros 2 genotipos de mutaciones TP53
#     * Formula = ~genotype + compound  ## Estaríamos evaluando los efectos de cada variable de forma independiente, no capturaríamos cómo la interacción entre genotype y compound afecta en la expresión génica.
#     * Formula = ~group 
#         metadata$group = factor(paste(metadata$genotype, metadata$compound)) # Haciendo esto combinamos todas las variables en una sola, es útil cuando queremos analizar todas las combinaciones posibles y compararlas entre sí

# Histograma de p-valores (genes con baseMean > 1): debería ser plano + pico cerca de 0
hist(res$pvalue[res$baseMean > 1], breaks = 20, main = "Distribución de p-valores", xlab = "p-valor")

# Tabla de resultados con símbolos
res_df <- as.data.frame(res)
res_df$Gene.ID   <- rownames(res_df)
res_df$Gene.Name <- rownames(res_df)
res_df$etiqueta  <- ifelse(is.na(res_df$Gene.Name) | res_df$Gene.Name == "",
                           res_df$Gene.ID, res_df$Gene.Name)
head(res_df)

cat("Genes con padj = NA (filtrado independiente/outliers):", sum(is.na(res_df$padj)), "\n")


# Los genes diferencialmente expresados, en base a un umbral de padj = 0.05 y LFC = 1
deg <- res_df[which(res_df$padj < 0.05 & abs(res_df$log2FoldChange) > 0.7), ]
n_up   <- sum(deg$log2FoldChange > 0)
n_down <- sum(deg$log2FoldChange < 0)
cat("DEGs totales:", nrow(deg), "| sobreexpresados:", n_up, "| infraexpresados:", n_down, "\n")


# Top 10 genes por padj (desempate por |log2FC|)
res_ordered <- res_df[order(res_df$padj, -abs(res_df$log2FoldChange)), ]
topN <- head(res_ordered, 10)
topN[, c("Gene.ID", "etiqueta", "baseMean", "log2FoldChange", "padj")]
cat("Gen con menor padj:", topN$etiqueta[1], "| log2FC =", topN$log2FoldChange[1],
    "| padj =", topN$padj[1], "\n")
cat("De los", 10, "top, sobreexpresados:", sum(topN$log2FoldChange > 0), "\n")

# ------------------------------------------------------------------------------
# Controles adicionales
# ------------------------------------------------------------------------------

# Podemos comparar estos controles para ver si todo ha ido bien con el proyecto en el Expression Atlas
# https://www.ebi.ac.uk/gxa/experiments/E-MTAB-5244/Results?specific=true&geneQuery=%255B%255D&filterFactors=%257B%257D&cutoff=%257B%2522foldChange%2522%253A11%252C%2522pValue%2522%253A0.01%257D&regulation=%2522UP_DOWN%2522

# Fusionar el nombre del gen con el dataframe para poder comparar los datos usando los nombres de los genes
res_df = as.data.frame(res)
head(res_df)

# Añadir los nombres de los genes como nueva columna
res_df$Gene.Name <- rownames(res_df)
head(res_df)

genes_to_check = c("UBR2", "MC4R", "CADM2", "LEP", "SIM1", "BDNF", "FTO", "NTRK2", "KSR2", "MRAP2")
res_df[res_df$Gene.Name %in% genes_to_check, c("Gene.Name", "baseMean", "log2FoldChange", "padj")]

# ------------------------------------------------------------------------------
# 6. Visualización de los resultados
# ------------------------------------------------------------------------------

# MA plot
plotMA(res, 
       ylim = c(-1.5, 1.5), 
       xlim = c(30, 50)) # Los valores azules son los genes que pasan el umbral que hemos especificado del alpha

# Volcano plot
# BiocManager::install('EnhancedVolcano')
library(EnhancedVolcano)

EnhancedVolcano(res_df, lab=rownames(res_df), x='log2FoldChange', y='pvalue', labSize = 3, axisLabSize = 10)

# Podemos marcar de diferente color los DEGs
vol <- res_df[!is.na(res_df$padj), ]
vol$categoria <- "NS"
vol$categoria[vol$padj < 0.05 & vol$log2FoldChange >  0.7] <- "Up"
vol$categoria[vol$padj < 0.05 & vol$log2FoldChange < -0.7] <- "Down"
ggplot(vol, aes(log2FoldChange, -log10(padj), colour = categoria)) +
  geom_point(alpha = 0.5) +
  scale_colour_manual(values = c(Down = "blue", NS = "grey70", Up = "red")) +
  geom_vline(xintercept = c(-0.8, 0.8), linetype = 2) +
  geom_hline(yintercept = -log10(0.05), linetype = 2) +
  ggtitle(paste("Obeso2 vs Normopeso"))


### O siendo más estrictos
EnhancedVolcano(res_df, lab=res_df$Gene.Name, x='log2FoldChange', y='pvalue', pCutoff=1e-20, FCcutoff=5, labSize = 3, axisLabSize = 10)


# HeatMap
library(pheatmap)

mat_deg <- t(scale(t(assay(vsd)[deg$Gene.ID, ]))) # Escala y transpone la matriz
mat_deg <- mat_deg[complete.cases(mat_deg), ] # elimina genes sin varianza (NaN)

pheatmap(mat_deg, show_rownames = TRUE,
         annotation_col = as.data.frame(colData(dds)["Condition"]),
         color = colorRampPalette(c("blue", "white", "red"))(50),
         main = "DEGs")

# Extracción de lista top genes diferencialmente expresados

# Ordenar por significancia ajustada
top37 <- head(res_ordered, 10)
mat37 <- assay(vsd)[top37$Gene.ID, ] # valores VST de esos genes
rownames(mat37) <- make.unique(top37$etiqueta) # símbolos como nombres de fila
mat37_scaled <- t(scale(t(mat37))) # escala cada gen

pheatmap(mat37_scaled,
         cluster_rows = TRUE, cluster_cols = TRUE,
         annotation_col = as.data.frame(colData(dds)["Condition"]),
         fontsize_row = 5,
         color = colorRampPalette(c("blue", "white", "red"))(50),
         main = "Top 10 genes por padj")


# ------------------------------------------------------------------------------
# 7. Análisis de enriquecimiento
# ------------------------------------------------------------------------------

pkgs_bioc <- c("clusterProfiler", "org.Hs.eg.db", "ReactomePA", "enrichplot")
for (p in pkgs_bioc) {
  if (!requireNamespace(p, quietly=TRUE)) BiocManager::install(p)
  library(p, character.only = TRUE)
}


## GO y Reactome trabajan con un indicador ENTREZID, así que vamos a convertir los IDs Ensembl de nuetro análisis para que coincidan.

map <- bitr(rownames(dds), fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
nrow(map) # genes con equivalencia en ENTREZID

# KIAA1109 no es ha mapeado. Es porque su nombre actual es BLTP1
bitr("BLTP1", fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)

# Añadir el dato a map
map <- rbind(map[1:16, ], 
             data.frame(SYMBOL = "KIAA1109", ENTREZID = "84162"), 
             map[17:nrow(map), ])
map

## Creamos un conjunto de datos con símbolos únicos y los resultados de significancia
genes_df <- unique(data.frame(symbol = res_df$Gene.Name,
                              log2FC = res_df$log2FoldChange,
                              padj = res_df$padj,
                              stringsAsFactors = FALSE))

# Ahora vamos a ver, del total de genes de nuestro estudio, cuáles de los diferencialmente expresados están bien mapeados con la base de datos
universe_entrez <- unique(map$ENTREZID)
deg_entrez      <- unique(map$ENTREZID[map$SYMBOL %in% deg$Gene.ID])
length(deg_entrez)


# Realizamos el ORA con GO (Biological Process). En este punto es importante ver que si no hay ningún término significativo, el análisis devolverá un NULL y las líneas siguientes dará error. En ese caso, habrá que revisar los umbrales de los DEGs o trabajar con el conjunto completo de genes

ego_bp <- enrichGO(gene = deg_entrez, # universe = universe_entrez para comparar con la totalidad del genoma humano,
                   OrgDb = org.Hs.eg.db, keyType = "ENTREZID",
                   ont = "BP", # BP (proceso biológico), MF (función molecular), CC (componente celular)
                   pAdjustMethod = "BH",
                   pvalueCutoff = 0.05, qvalueCutoff = 0.05, # 1 en vez de 0.05 porque no hay términos significativos
                   minGSSize = 5, maxGSSize = 1000,
                   readable = TRUE)

ego_df <- as.data.frame(ego_bp)
nrow(ego_df) # nº de términos significativos
head(ego_df[, c("ID", "Description", "GeneRatio", "Count", "p.adjust", "geneID")]) # el primero es el principal

dotplot(ego_bp, showCategory = 10) + ggtitle("GO:BP enrichment (ORA)") + theme(axis.text.y=element_text(size=8))
ego_bp_symbol <- setReadable(ego_bp, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")
cnetplot(ego_bp_symbol, showCategory = 6)


## Realizamos ORA con Reactome
e_reactome <- enrichPathway(gene = deg_entrez,
                            organism = "human",
                            pvalueCutoff = 1,
                            pAdjustMethod = "BH",
                            #universe = universe_entrez, # Para que compare contra el genoma humano
                            minGSSize = 5,
                            maxGSSize = 1000,
                            qvalueCutoff = 1,
                            readable = TRUE)


e_reactome_df <- as.data.frame(e_reactome)
nrow(e_reactome_df) # nº de términos significativos
head(e_reactome_df[, c("ID", "Description", "GeneRatio", "Count", "p.adjust", "geneID")]) # el primero es el principal

dotplot(e_reactome, showCategory = 10) + ggtitle("Reactome enrichment (ORA)") + theme(axis.text.y=element_text(size=6))
e_reactome_symbol <- setReadable(e_reactome, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")
cnetplot(e_reactome_symbol, showCategory = 6)




# ------------------------------------------------------------------------------
### GSEA (Gene set enrichment analysis)
# ------------------------------------------------------------------------------

# En los GSEA no se necesita un umbral de DEGs, ya que usa todos los genes ordenados. Por lo tanto, vamos a ordenarlos por 'stat' (log2GC dividido por su error), que penaliza los genes con pocos conteos

# Unimos los resultados de DESeq2 con la correspondencia SYMBOL-ENTREZID
gl <- merge(res_df[, c("Gene.Name", "stat")],
            map,
            by.x = "Gene.Name",
            by.y = "SYMBOL")

# Eliminamos genes sin estadístico
gl <- gl[!is.na(gl$stat), ]

# Ordenamos por valor absoluto de stat, de mayor a menor
gl <- gl[order(abs(gl$stat), decreasing = TRUE), ]

# Eliminamos duplicados por ENTREZID, conservando el mayor |stat|
gl <- gl[!duplicated(gl$ENTREZID), ]

# Creamos el vector ordenado de estadísticos
geneList <- sort(setNames(gl$stat, gl$ENTREZID),
                 decreasing = TRUE)

gsea_go <- gseGO(geneList = geneList, OrgDb = org.Hs.eg.db, keyType = "ENTREZID",
                 ont = "BP", minGSSize = 10, maxGSSize = 1000,
                 pAdjustMethod = "BH", pvalueCutoff = 1, eps = 0, verbose = FALSE)

head(gsea_go@result[, c("Description", "NES", "p.adjust")], 20) # NES > 0 enriquecimiento en genes sobreexpresados, NES < 0 enriqucimiento en genes infraexpresados

dotplot(gsea_go, showCategory = 10) +
  ggtitle("GSEA GO:BP") +
  theme(axis.text.y = element_text(size = 6))

ridgeplot(gsea_go, showCategory = 6) + ggtitle("GSEA GO:BP") + theme(axis.text.y = element_text(size = 8))

## Cómo interpretar un gráfico ridge:
### Cada cresta corresponde a un conjunto de genes (término o ruta) que es significativo en el análisis GSEA.
### El eje X es la métrica que utilizamos para ordenar los genes, el estadístico de 'stat'.
### La forma de la cresta es la distribución (densidad) de esa métrica en los genes que componen el conjunto. Una cresta desplazada a la derecha (valores positivos) indica que sus genes tienden a estar sobreexpresados en la condición de interés (NES > 0). Si está a la izquierda, tienden a estar infraexpresados (NES < 0). Una cresta centrada en 0 indica que no hay desplazamiento.
### La altura indica dónde se concentran los genes, no significa más expresión, ni más importante


gsea_reactome <- gsePathway(
  geneList = geneList,
  organism = "human",
  minGSSize = 10,
  pvalueCutoff = 1,
  pAdjustMethod = "BH"
)

dotplot(gsea_reactome, showCategory = 10) +
  ggtitle("GSEA Reactome") +
  theme(axis.text.y = element_text(size = 8))

ridgeplot(gsea_reactome, showCategory = 6) + ggtitle("GSEA Reactome") + theme(axis.text.y = element_text(size = 8))
