# Pipeline FASTQ-to-GWAS en *Saccharomyces cerevisiae* (Resistencia a Cafeína)

Flujo de trabajo reproducible construido con **Snakemake**, **BWA-MEM**, **SAMtools**, **BCFtools** y **PLINK 2** para procesar lecturas genómicas crudas (`FASTQ`) de 10 cepas de *Saccharomyces cerevisiae* (*1,011 Yeast Genomes*) y realizar un estudio de asociación del genoma completo (**GWAS**) sobre tolerancia a cafeína (`YPDCAFEIN40`).

## Arquitectura del Pipeline

1. **Adquisición y Control de Calidad:** Descarga desde ENA (`ERP014555`) con verificación `gzip`, análisis por muestra con **FastQC** y reporte consolidado **MultiQC** (`results/qc/multiqc_report.html`).
2. **Alineamiento y Llamado de Variantes:** Mapeo contra **S288C (R64-1-1)** con **BWA-MEM**, ordenamiento con **SAMtools** y llamado conjunto diploide con **BCFtools** (`results/variants/cohort_filtered.vcf.gz`, **247,105 variantes**).
3. **Validación y GWAS Poblacional:** Cruce posicional de las 10 cepas (`CRL`, `BVH`, `CAS`, `BTD`, `CMP`, `BPG`, `CMT`, `AQM`, `CMM`, `CMC`) frente a `1011GWAS_matrix` (**73,717 SNPs** coincidentes) y regresión lineal (`plink2 --glm` + **10 PCs**) en **971 cepas** y **83,318 SNPs** para `YPDCAFEIN40`.

## Resultados Principales del GWAS (`YPDCAFEIN40`)

![Manhattan y QQ-Plot GWAS Cafeína](results/gwas/manhattan_qq_caffeine.png)

| Cromosoma | Posición (pb) | ID SNP | Alelo | Beta ($\beta$) | Error Estándar | Estadístico $t$ | Valor $p$ | $-\log_{10}(p)$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **XI** | 315,021 | `rs45713` | 1 | +0.0852 | 0.0109 | 7.78 | $1.87 \times 10^{-14}$ | 13.73 |
| **XV** | 446,862 | `rs71873` | 1 | +0.0540 | 0.0071 | 7.60 | $6.95 \times 10^{-14}$ | 13.16 |
| **XV** | 416,083 | `rs71592` | 1 | +0.0677 | 0.0089 | 7.58 | $8.15 \times 10^{-14}$ | 13.09 |
| **XV** | 414,454 | `rs71569` | 1 | -0.0511 | 0.0068 | -7.55 | $9.98 \times 10^{-14}$ | 13.00 |
| **XVI** | 719,810 | `rs81716` | 1 | +0.0834 | 0.0111 | 7.53 | $1.15 \times 10^{-13}$ | 12.94 |
| **X** | 599,205 | `rs42542` | 1 | +0.0652 | 0.0088 | 7.38 | $3.51 \times 10^{-13}$ | 12.46 |
| **XV** | 415,728 | `rs71587` | 1 | -0.0525 | 0.0071 | -7.37 | $3.74 \times 10^{-13}$ | 12.43 |
| **XV** | 550,611 | `rs72725` | 1 | +0.0680 | 0.0093 | 7.33 | $4.73 \times 10^{-13}$ | 12.33 |
| **XVI** | 471,369 | `rs79965` | 1 | +0.0648 | 0.0088 | 7.33 | $4.98 \times 10^{-13}$ | 12.30 |
| **VII** | 657,343 | `rs28721` | 1 | +0.0785 | 0.0107 | 7.32 | $5.24 \times 10^{-13}$ | 12.28 |

## Reproducción Rápida

```bash
conda env create -f environments/environment.yml
conda activate gwas_yeast
snakemake -s workflow/Snakefile --cores 4
python3 scripts/run_gwas_analysis.py
```

## Diagrama DAG del Flujo Automatizado (Snakemake)

![Diagrama DAG del Pipeline](results/dag.png)

## Interpretación Biológica y Estadística de Resultados

* **Reproducibilidad y Llamado de Variantes:** A partir de 10 cepas naturales secuenciadas desde datos crudos (`FASTQ`), el flujo automatizado identificó 247,105 variantes de alta calidad (`QUAL >= 30`, `DP >= 10`), recuperando **73,717 de los 83,794 SNPs (~88%)** presentes en la matriz poblacional publicada (`1011GWAS_matrix`), lo que valida la precisión del alineamiento contra el genoma de referencia S288C (16 cromosomas nucleares) incluso en cepas de baja cobertura.
* **Control de Estructura Poblacional (PCA y QQ-Plot):** La inclusión de los primeros 10 componentes principales (`PC1–PC10`) como covariables en `PLINK 2` controló eficazmente la estratificación genética entre clados de *Saccharomyces cerevisiae*, evitando falsos positivos a lo largo del genoma y mostrando desviación únicamente en la cola superior asociada a señales reales.
* **Loci Asociados a Tolerancia a Cafeína (`YPDCAFEIN40`):** Se detectaron múltiples variantes que superan ampliamente el umbral de significancia de Bonferroni ($p < 6.0 \times 10^{-7}$), destacando tres regiones genómicas principales:
  1. **Cromosoma XI (`pos 315,021`, `rs45713`, $p = 1.87 \times 10^{-14}$):** Señal más fuerte del estudio ($\beta = +0.0852$), asociada a un incremento significativo en la tasa de crecimiento relativa bajo estrés por cafeína.
  2. **Cromosoma XV (`pos 414,454 – 550,611`):** Bloque de variantes en fuerte desequilibrio de ligamiento (`rs71873`, `rs71592`, `rs71569`, `rs71587`, `rs72725`, $p < 5 \times 10^{-13}$) que evidencia una región reguladora o codificante clave en la respuesta celular a cafeína (vía de señalización TORC1 / integridad de pared celular).
  3. **Cromosoma XVI (`pos 471,369` y `719,810`) y Cromosoma X (`pos 599,205`):** Loci secundarios altamente significativos que respaldan la arquitectura poligénica de la tolerancia a alcaloides en poblaciones silvestres y domesticadas de levadura.

## Anotación Funcional de Genes Candidatos (`GFF3`)

Los 20 SNPs más significativos fueron anotados posicionalmente frente al archivo `Saccharomyces_cerevisiae.R64-1-1.gff3` de Ensembl Fungi (`scripts/annotate_variants.py`), generando la tabla completa en `results/gwas/annotated_candidate_genes.tsv`.

## Diagrama DAG del Flujo Automatizado (Snakemake)

![Diagrama DAG del Pipeline](results/dag.png)

## Interpretación Biológica y Estadística de Resultados

* **Validación Genotípica (10 cepas):** De 247,105 variantes filtradas (`QUAL >= 30`, `DP >= 10`), **73,717 SNPs (~88%)** coinciden posicionalmente con `1011GWAS_matrix` a lo largo de los 16 cromosomas nucleares de S288C.
* **Control de Estructura Poblacional (PCA):** La inclusión de 10 componentes principales (`PC1–PC10`) en `PLINK 2` corrigió la estratificación entre clados naturales de levadura, manteniendo controlada la inflación genómica en el *QQ-plot*.
* **Arquitectura Genética de Tolerancia a Cafeína (`YPDCAFEIN40`):** Las señales más significativas en los cromosomas **XI** (`pos 315,021`, $p = 1.87 \times 10^{-14}$), **XV** (`pos 414,454–550,611`, $p < 5 \times 10^{-13}$) y **XVI** (`pos 471,369` y `719,810`) identifican loci clave asociados a vías de respuesta a estrés por cafeína (señalización TORC1, transporte y mantenimiento de pared celular).
