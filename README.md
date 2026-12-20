# Actividad2_RNAseq_G10
UNIR - Máster en Bioinformática. Asignatura: Secuenciación y ómicas de próxima generación. Repositorio con los scripts y los archivos usados para la elaboración del póster de la Actividad 2.

## Autores

- Valeria Natalie Fernández
- Miguel Ángel García
- Marta Pacheco
- María Isabel Rivero
- Ricardo Vidal

## Consideraciones

- Los datos utilizados corresponden a un experimento de RNA-seq simulado, no a muestras biológicas reales.
- El conjunto de datos está limitado a 37 genes, por lo que los resultados estadísticos y de enriquecimiento funcional deben interpretarse teniendo en cuenta el reducido tamaño del experimento.
- Los resultados de expresión diferencial dependen de los umbrales estadísticos y de cambio de expresión establecidos en el pipeline.
- El análisis de enriquecimiento funcional debe interpretarse con cautela debido al reducido número de genes disponibles.

# Análisis en LINUX de control de calidad, depuración y conteo

## Descripción del proyecto

Este repositorio contiene el pipeline del análisis en un script de Bash (script.sh), el cual incluye, desde la creación de un entorno virtual con miniconda para la instalación de librerías , hasta los controles de calidad con FastQ y depuraciones varias que preceden al conteo ejecutado con la librería salmon.

El objetivo consiste en ofrecer unos conteos de los genes comprendidos en la muestra, para el posterior análisis de expresión diferencial en R.

El análisis se centra en la comparación de dos condiciones experimentales:

- **Obeso2:** tres muestras correspondientes a Marge Simpson, Patty Bouvier y Selma Bouvier.
- **Normopeso:** tres muestras correspondientes a Bart Simpson, Lisa Simpson y Maggie Simpson.

Los datos simulados contienen transcritos correspondientes a 37 genes humanos.

## Estructura del repositorio

```text
.
├── Descarga/
│   ├── Referencia.fasta
│   ├── Fastqs/
│   │   ├── AbrahamSimpson_R1.fasta.gz
│   │   ├── AbrahamSimpson_R2.fasta.gz
│   │   ├── BartSimpson_R1.fasta.gz
│   │   ├── BartSimpson_R2.fasta.gz
│   │   ├── HomerSimpson_R1.fasta.gz
│   │   ├── HomerSimpson_R2.fasta.gz
│   │   ├── LisaSimpson_R1.fasta.gz
│   │   ├── LisaSimpson_R2.fasta.gz
│   │   ├── MaggieSimpson_R1.fasta.gz
│   │   ├── MaggieSimpson_R2.fasta.gz
│   │   ├── MargeSimpson_R1.fasta.gz
│   │   ├── MargeSimpson_R2.fasta.gz
│   │   ├── PattyBouvier_R1.fasta.gz
│   │   ├── PattyBouvier_R2.fasta.gz
│   │   ├── SelmaBouvier_R1.fasta.gz
│   │   └── SelmaBouvier_R2.fasta.gz
│
└── script.sh

```

| Archivo | Descripción |
|---|---|
| `Fastqs/` | Directorio contenedor de los Fastqs para el input. |
| `LisaSimpson_R1.fasta.gz` | Ejemplo de Fastq para input. |
| `Referencia.fasta` | Archivo necesario o para que la librería salmon haga el índice del transcriptoma. |
| `script.sh` | Script principal del análisis bioinformático. |

## Desarrollo del análisis

### El script automatiza las siguientes etapas:

**1.Configuración del entorno:** activación del entorno de Conda Simpsons, que contiene las herramientas necesarias: FastQC, SeqKit y Salmon, entre otras.

**2.Control de calidad inicial:** análisis de los archivos FASTQ originales mediante FastQC, cuyos resultados se almacenan en Quality/Raw/.

**3.Identificación de muestras:** generación del archivo muestras.txt, que recoge los nombres de las muestras y permite automatizar el procesamiento mediante bucles.

**4.Depuración de lecturas:** selección de las lecturas identificadas como /1 para los archivos R1 y /2 para los archivos R2 mediante SeqKit, con el objetivo de eliminar los registros duplicados detectados durante la revisión inicial. Los archivos resultantes se guardan en Limpio/.

**5.Comprobación de sincronización:** extracción de los identificadores de las lecturas de cada pareja R1-R2 y comparación mediante diff. La ausencia de diferencias permite comprobar que ambas listas mantienen los mismos identificadores y el mismo orden.

**6.Control de calidad y filtrado:** no se realiza un filtrado adicional de calidad, ya que las muestras presentan una calidad inicial excelente.

**7.Cuantificación con Salmon:** construcción del índice del transcriptoma a partir de Referencia.fasta y posterior pseudoalineamiento de las lecturas paired-end de cada muestra. Los resultados se generan en salmon_output/.

**8.Organización de los resultados:** copia de los archivos quant.sf generados por Salmon a la carpeta Conteos/, renombrándolos con el identificador de cada muestra para facilitar su utilización en el análisis posterior en R.

## Resultados generados

### Entre los principales archivos y directorios generados durante el procesamiento se encuentran:

**-muestras.txt:** listado de las muestras analizadas.

**-Quality/Raw/:** informes de calidad inicial de FastQC.

**-Limpio/:** archivos FASTQ depurados.

**-Sincronizacion/:** archivos de identificadores empleados para comprobar la correspondencia entre R1 y R2.

**-indice_transcriptoma/:** índice de referencia construido con Salmon.

**-salmon_output/:** resultados completos de cuantificación de Salmon para cada muestra. Más extendido en el siguiente apartado

**-Conteos/:** archivos quant.sf renombrados y preparados para su importación en R.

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

## Ejecución del pipeline

1. Clonar o descargar el repositorio.
2. Cargarlo en una máquina virtual con consola de BASH, preferiblemente LINUX o usar consola WSL en windows
3. Comprobar que los archivos de entrada se encuentran en las ubicaciones indicadas en la estructura del proyecto.
4. Ejecutar el script en la consola con `./script.sh` desde el directorio en el que se encuentre el fichero



# Análisis en R de expresión diferencial (DEA) en obesidad mediante RNA-seq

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
└── README_R.md
```

### Archivos de entrada

| Archivo | Descripción |
|---|---|
| `conteos/` | Directorio con los resultados de cuantificación de Salmon para las seis muestras. |
| `Design.csv` | Metadatos de las muestras, incluyendo condición experimental y sexo. |
| `Transcrito_a_Gen.tsv` | Tabla de correspondencia entre identificadores de transcritos y símbolos génicos. |
| `pipeline_DEA.R` | Script principal del análisis bioinformático. |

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

**Actividad grupal — Máster en Bioinformática**  
*Secuenciación y ómicas de próxima generación*
