#!/bin/bash

# Script para corregir fastq

read -p "Introducir nombre del personaje " nombre

# Conservar reads forward en R1: R1_filtered
seqkit grep -r -p '/1$' Fastqs/${nombre}_R1.fastq.gz -o Fastqs/${nombre}_R1_filtered.fastq.gz

# Conservar reads reverse en R2: R2_filtered
seqkit grep -r -p '/2$' Fastqs/${nombre}_R2.fastq.gz -o Fastqs/${nombre}_R2_filtered.fastq.gz

# Descartar reads reverse en R1: R1_discarded
seqkit grep -r -p '/1$' -v Fastqs/${nombre}_R1.fastq.gz -o Fastqs/${nombre}_R1_discarded.fastq.gz

# Descartar reads forward en R2: R2_discarded
seqkit grep -r -p '/2$' -v Fastqs/${nombre}_R2.fastq.gz -o Fastqs/${nombre}_R2_discarded.fastq.gz


# Almacenar reads descartadas
seqkit seq -n Fastqs/${nombre}_R1_discarded.fastq.gz | sed 's|/1$||; s|/2$||' | sort > R1_ids.tmp
seqkit seq -n Fastqs/${nombre}_R2_discarded.fastq.gz | sed 's|/1$||; s|/2$||' | sort > R2_ids.tmp

# Número de lecturas descartadas
echo Número de reads descartadas en R1 = $(wc -l R1_ids.tmp)
echo Número de reads descartadas en R2 = $(wc -l R2_ids.tmp)

# Número de reads sin pareja
echo Numero de read desemparejadas = $(comm -3 R1_ids.tmp R2_ids.tmp | wc -l)


# Comprobar que las reads reverse descartadas existen en R1 filtrado
echo Número de reads reverse descartadas que SÍ existen en R1 = \
$(comm -12 \
    <(seqkit seq -n Fastqs/${nombre}_R1_discarded.fastq.gz | sed 's|/[12]$||' | sort -u) \
    <(seqkit seq -n Fastqs/${nombre}_R1_filtered.fastq.gz | sed 's|/[12]$||' | sort -u) | wc -l)

# Comprobar que las reads forward descartadas existen en R2 filtrado
echo Número de reads forward descartadas que SÍ existen en R2 = \
$(comm -12 \
        <(seqkit seq -n Fastqs/${nombre}_R2_discarded.fastq.gz | sed 's|/[12]$||' | sort -u) \
        <(seqkit seq -n Fastqs/${nombre}_R2_filtered.fastq.gz | sed 's|/[12]$||' | sort -u) | wc -l)


# Comprobar que las reads reverse descartadas existen en R2 filtrado
echo Número de reads reverse descartadas que NO existen en R2 = \
$(comm -23 \
    <(seqkit seq -n Fastqs/${nombre}_R1_discarded.fastq.gz | sed 's|/[12]$||' | sort -u) \
    <(seqkit seq -n Fastqs/${nombre}_R2_filtered.fastq.gz | sed 's|/[12]$||' | sort -u) | wc -l)
	
# Comprobar que las reads forward descartadas existen en R1 filtrado
echo Número de reads forward descartadas que NO existen en R1 = \
$(comm -23 \
	<(seqkit seq -n Fastqs/${nombre}_R2_discarded.fastq.gz | sed 's|/[12]$||' | sort -u) \
	<(seqkit seq -n Fastqs/${nombre}_R1_filtered.fastq.gz | sed 's|/[12]$||' | sort -u) | wc -l)

# Comprobar que las lecturas están en el mismo orden en R1 y R2
echo Secuencias que NO están en el mismo orden en R1 y R2 = \
	$(diff <(seqkit seq -n Fastqs/${nombre}_R1_filtered.fastq.gz | sed 's|/[12]$||') \
	<(seqkit seq -n Fastqs/${nombre}_R2_filtered.fastq.gz | sed 's|/[12]$||') | wc -l)
