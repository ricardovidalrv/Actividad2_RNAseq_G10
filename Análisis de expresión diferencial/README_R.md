# Análisis de expresión diferencial (DEA) en obesidad mediante RNA-seq

## Descripción del proyecto

Este repositorio contiene el pipeline de análisis de expresión diferencial (*Differential Expression Analysis*, DEA) desarrollado para la actividad grupal de **Secuenciación y ómicas de próxima generación** del Máster en Bioinformática.

El objetivo es identificar diferencias en los perfiles de expresión génica entre individuos con obesidad y normopeso a partir de datos transcriptómicos simulados obtenidos mediante RNA-seq.

El análisis se centra en la comparación de dos condiciones experimentales:

- **Obeso2:** tres muestras correspondientes a Marge Simpson, Patty Bouvier y Selma Bouvier.
- **Normopeso:** tres muestras correspondientes a Bart Simpson, Lisa Simpson y Maggie Simpson.

Los datos simulados contienen transcritos correspondientes a 37 genes humanos.

## Estructura del repositorio

```text
.
├── conteos/
│   ├── BartSimpson_quant.sf
│   ├── LisaSimpson_quant.sf
│   ├── MaggieSimpson_quant.sf
│   ├── MargeSimpson_quant.sf
│   ├── PattyBouvier_quant.sf
│   └── SelmaBouvier_quant.sf
│
├── Design.csv
├── Transcrito_a_Gen.tsv
├── pipeline_DEA.R
└── README.md
```

### Archivos de entrada

| Archivo | Descripción |
|---|---|
| `conteos/` | Directorio con los resultados de cuantificación de Salmon para las seis muestras. |
| `Design.csv` | Metadatos de las muestras, incluyendo condición experimental y sexo. |
| `Transcrito_a_Gen.tsv` | Tabla de correspondencia entre identificadores de transcritos y símbolos génicos. |
| `pipeline_DEA.R` | Script principal del análisis bioinformático. |

### Archivos de cuantificación

Los seis archivos `*_quant.sf` se generan mediante Salmon y contienen las estimaciones de abundancia de cada transcrito.

Su estructura sigue el formato estándar de Salmon:

| Columna | Descripción |
|---|---|
| `Name` | Identificador del transcrito. |
| `Length` | Longitud del transcrito (nt). |
| `EffectiveLength` | Longitud efectiva utilizada en la cuantificación. |
| `TPM` | Abundancia normalizada en Transcripts Per Million. |
| `NumReads` | Número estimado de lecturas asignadas al transcrito. |

Estos archivos constituyen la entrada para la obtención de la matriz de conteos agregada a nivel génico mediante `tximport`.

## Pipeline de análisis

El análisis se desarrolla íntegramente en R mediante el script `pipeline_DEA.R` y comprende las siguientes etapas:

### 1. Instalación y carga de dependencias

Instalación y carga de los paquetes necesarios para el procesamiento, análisis estadístico, enriquecimiento funcional y visualización de los resultados.

### 2. Importación y preparación de los datos

- Lectura de los metadatos experimentales (`Design.csv`).
- Selección de las seis muestras correspondientes a las condiciones Obeso2 y Normopeso.
- Preparación de la tabla de correspondencia transcrito-gen (`Transcrito_a_Gen.tsv`).
- Identificación de los archivos de cuantificación de Salmon.

### 3. Obtención de la matriz de conteos con tximport

Se utiliza `tximport` para importar los archivos de Salmon y agregar las estimaciones de abundancia de los transcritos a nivel génico.

Se establece `countsFromAbundance = "lengthScaledTPM"` para obtener estimaciones de conteos escaladas por longitud a partir de las abundancias TPM.

### 4. Análisis exploratorio y expresión diferencial

Se utiliza **DESeq2** para realizar el análisis de expresión diferencial entre las dos condiciones experimentales.

Las principales operaciones incluyen:

- Construcción del objeto `DESeqDataSet`.
- Filtrado de genes con baja expresión.
- Transformación estabilizadora de varianza (VST).
- Análisis de componentes principales (PCA).
- Estimación de cambios de expresión mediante el modelo de DESeq2.
- Identificación de genes diferencialmente expresados (DEGs).

Para la identificación de DEGs se consideran los siguientes umbrales:

- Valor de significación ajustado: `padj < 0.05`.
- Cambio de expresión: `|log2FoldChange| > 0.7`.

La comparación se realiza en el sentido **Obeso2 vs Normopeso**.

### 5. Visualización de resultados

Se generan diferentes representaciones gráficas para facilitar la interpretación de los resultados:

- PCA: distribución de las muestras según su perfil de expresión.
- MA plot: relación entre abundancia media y cambio de expresión.
- Volcano plot: representación conjunta de significación estadística y cambio de expresión.
- Heatmap: patrones de expresión de los genes diferencialmente expresados.

### 6. Análisis de enriquecimiento funcional

Se realiza un análisis de sobre-representación (ORA, *Over-Representation Analysis*) para explorar la posible implicación funcional de los genes diferencialmente expresados.

Se utilizan dos recursos:

- **Gene Ontology (GO):** análisis de enriquecimiento de procesos biológicos (Biological Process, BP) mediante `clusterProfiler`.
- **Reactome:** identificación de rutas biológicas mediante `ReactomePA`.

Los resultados se representan mediante gráficos de puntos (*dotplots*) y redes de interacción gen-término (*cnetplots*).

## Dependencias

El pipeline requiere R y los siguientes paquetes:

**Bioconductor**
- `tximport`
- `DESeq2`
- `clusterProfiler`
- `org.Hs.eg.db`
- `ReactomePA`
- `enrichplot`
- `EnhancedVolcano`

**CRAN**
- `ggplot2`
- `pheatmap`
- `svglite`
- `here`

Las dependencias pueden instalarse desde R mediante:

```r
# Instalar BiocManager
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

# Paquetes de Bioconductor
bioc_packages <- c(
  "tximport",
  "DESeq2",
  "clusterProfiler",
  "org.Hs.eg.db",
  "ReactomePA",
  "enrichplot",
  "EnhancedVolcano"
)

BiocManager::install(bioc_packages)

# Paquetes de CRAN
cran_packages <- c(
  "ggplot2",
  "pheatmap",
  "svglite",
  "here"
)

install.packages(cran_packages)
```

## Ejecución del pipeline

1. Clonar o descargar el repositorio.
2. Abrir el proyecto desde RStudio o establecer el directorio de trabajo en la raíz del repositorio.
3. Comprobar que los archivos de entrada se encuentran en las ubicaciones indicadas en la estructura del proyecto.
4. Ejecutar el script `pipeline_DEA.R`.

El script utiliza `here::here()` para construir las rutas de los archivos a partir del directorio raíz del proyecto, evitando depender de rutas absolutas específicas de cada ordenador.

```r
source("pipeline_DEA.R")
```

## Consideraciones

- Los datos utilizados corresponden a un experimento de RNA-seq simulado, no a muestras biológicas reales.
- El conjunto de datos está limitado a 37 genes, por lo que los resultados estadísticos y de enriquecimiento funcional deben interpretarse teniendo en cuenta el reducido tamaño del experimento.
- Los resultados de expresión diferencial dependen de los umbrales estadísticos y de cambio de expresión establecidos en el pipeline.
- El análisis de enriquecimiento funcional debe interpretarse con cautela debido al reducido número de genes disponibles.

## Autores

- Valeria Natalie Fernández
- Miguel Ángel García
- Marta Pacheco
- María Isabel Rivero
- Ricardo Vidal

**Actividad grupal — Máster en Bioinformática**  
*Secuenciación y ómicas de próxima generación*
