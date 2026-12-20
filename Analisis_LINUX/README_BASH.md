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
├── README_BASH.md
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
