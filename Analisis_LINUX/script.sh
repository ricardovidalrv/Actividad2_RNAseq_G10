# 1º CREO UN ENTORNO EN MINICONDA CON LOS PAQUETES NECESARIOS
conda create -n Simpsons -c bioconda -c conda-forge -c defaults -c r fastqc fastp salmon seqkit

# 2º ACTIVO EL ENTORNO
# Según he visto, para que pueda activarse desde un ejecutable, primero debo
# ejecutar lo siguiente:
source "$(conda info --base)/etc/profile.d/conda.sh"
# Y ahora ya lo activo:
conda activate Simpsons

# 3º ELMINAR FASTQ QUE NO SE USARÁN
rm Descarga/Fastqs/Homer* Descarga/Fastqs/Abraham*

# 4º CREO LAS CARPETAS QUE PUEDEN SER NECESARIAS PARA CONTROL DE CALIDAD Y FILTRADO
mkdir -p Quality/Raw Quality/Filtered Trimmed

# 5º HAGO EL ANÁLISIS DE CALIDAD PREVIO AL FILTRADO
## El siguiente hace análisis sobre todos los Fastqs, para ir a alguno en 
## específico, cambiar el *fastq.gz por el nombre del archivo
fastqc Descarga/Fastqs/*fastq.gz --outdir Quality/Raw/ -t 32

# 6º CREO ARCHIVO PARA BULCES
## Este fichero me permitirá automatizar ciertos análisis que requieren en el
## prompt los archivos R1 y R2 de las muestras.
## Para que no salga la ruta antes del nombre de cada muestra, primero me muevo a 
## la carpeta con los Fasqs y desde ahí elaboro el fichero. Después regrso
cd Descarga/Fastqs
ls *fastq.gz | cut -d _ -f 1 | sort -u > ../../muestras.txt
cd ../..

# 7º ELIMINACIÓN DE DUPLICADOS
## Ahora que tengo un archivo que me permite hacer bucles con todas las muestras,
## puedo proceder cómodamente a la eliminación de duplicados, ya que había secuencias
## /1 en R2 y /2 en R1 que estaban repetidas en sus ficheros originales.
## Para los R1:
for i in $(cat muestras.txt); do seqkit grep -r -p '/1$' "Descarga/Fastqs/"$i"_R1.fastq.gz" -o "Limpio/"$i"_R1_clean.fastq.gz"; done
## Para los R2:
for i in $(cat muestras.txt); do seqkit grep -r -p '/2$' "Descarga/Fastqs/"$i"_R2.fastq.gz" -o "Limpio/"$i"_R2_clean.fastq.gz"; done
## Y compruebo que la cantidad de transcritos en los R1 y R2 correspondientes de
## cada muestra coincidan
seqkit stats Limpio/*fastq.gz

# 8º COMPRUEBO SINCRONIZACCIÓN DE MUESTRAS
## Salmon hace el pseaudoalineamiento entre R1 y R2 confiando en que estén
## ordenadas, es decir, la 1ª con la 1ª, la 2ª con la 2ª... así que es esencial
## que estén sincronizadas
## Para ello, primero creo una carpeta para comprobar la sincronización
mkdir Sincronizacion
## luego extraigo un txt con los identificadores para cada R1 y R2:
for i in $(cat muestras.txt); do seqkit seq -n "Limpio/"$i"_R1_clean.fastq.gz" | sed 's|/[12]$||' > "Sincronizacion/"$i"R1_clean_ids.txt"; done
for i in $(cat muestras.txt); do seqkit seq -n "Limpio/"$i"_R2_clean.fastq.gz" | sed 's|/[12]$||' > "Sincronizacion/"$i"R2_clean_ids.txt"; done
## Y por último los comparo (Si la consola no devuelve nada, es que están bien)
for i in $(cat muestras.txt); do diff -u "Sincronizacion/"$i"R1_clean_ids.txt" "Sincronizacion/"$i"R2_clean_ids.txt"; done

# 9º HAGO EL FILTRADO
## En este caso no es necesario, ya que las muestras tienen una calidad excelente

# 10º VUELVO A REVISAR LA CALIDAD DE LAS SECUENCIAS (ESTA VEZ LAS FILTRADAS)
## Como no he hecho filtrado, pues no hago el control de calidad posterior

# 11º CREO EL ÍNDICE DE TRANSCRIPTOMA QUE USARÁ SALMON CON LA REFERENCIA
salmon index -t Descarga/Referencia.fasta -i indice_transcriptoma

# 12º EJECUTO EL PSEUDOALINEAMIENTO Y CONTEO SALMON
for i in $(cat muestras.txt); do salmon quant -i indice_transcriptoma -l A -1 "Limpio/"$i"_R1_clean.fastq.gz" -2 "Limpio/"$i"_R2_clean.fastq.gz" -o "salmon_output/"$i; done

# 13º RENOMBRAR CONTEOS Y JUNTARLOS EN UNA CARPETA
## Dentro de cada una de las carpetas de resultados creadas por salmon, habrá un 
## archivo llamado "quant.sf". Ese es el que se usará en R, pero en todas las 
## muestras se llama igual, así que lo renombraremos para facilitar la
## identificación en el posterior análisis de R
## Además, para facilitar el acceso a los conteos, dentro de todo lo que devuelve 
## salmon, los juntaré todos a una carpeta
for i in $(cat muestras.txt); do cp "salmon_output/"$i"/quant.sf" "Conteos/"$i"_quant.sf"; done
