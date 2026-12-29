<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/images/logo/pulga_horizontal_dark.svg">
    <source media="(prefers-color-scheme: light)" srcset="docs/images/logo/pulga_horizontal_light.svg">
    <img alt="PULGA — Protein-guided Unreferenced Long-read Genome Assembler" src="docs/images/logo/pulga_horizontal_light.svg" width="620">
  </picture>
</p>

<p align="center">
  <a href="https://www.nextflow.io/"><img src="https://img.shields.io/badge/nextflow%20DSL2-%E2%89%A524.04.0-23aa62.svg" alt="Nextflow DSL2"></a>
  <a href="nextflow.config"><img src="https://img.shields.io/badge/version-1.3.0-74ACDF.svg" alt="Version 1.3.0"></a>
  <a href="bin/download_sifs.sh"><img src="https://img.shields.io/badge/containers-Singularity%20%7C%20Apptainer%20%7C%20Docker-1E4E8C.svg" alt="Containers"></a>
  <a href="https://doi.org/10.5281/zenodo.25141159"><img src="https://zenodo.org/badge/DOI/10.5281/zenodo.25141159.svg" alt="Zenodo DOI"></a>
  <a href="https://github.com/aabaricalla/PULGA/wiki"><img src="https://img.shields.io/badge/docs-GitHub%20Wiki-000000.svg" alt="GitHub Wiki"></a>
</p>

<p align="center">
  <strong>Laboratorio de Genómica y Bioinformática de Patógenos</strong> · Instituto de Biociencias, Biotecnología y Biología Traslacional (<strong>iB3</strong>), FCEN-UBA / CONICET<br>
  <a href="#español">Español</a> · <a href="#english">English</a> · <a href="#usage-of-ai">Usage of AI</a> · <a href="https://github.com/aabaricalla/PULGA/wiki">Documentación Completa (Wiki)</a>
</p>

---

<a id="español"></a>
## Español

**`PULGA` v1.3.0** (*Protein-guided Unreferenced Long-read Genome Assembler*, anteriormente `mito_nextflow`) es un pipeline modular en **Nextflow DSL2** para el ensamblaje *de novo*, curación, anotación dual, evaluación de completitud y reporte de **genomas organelares** (mitogenomas y plástidos, **unipartitos y multipartitos**) a partir de lecturas largas (**Oxford Nanopore** y **PacBio HiFi/CLR**).

### Características Clave
- **Modular, liviano y reanudable (`--mode` al estilo MitoZ)**: ejecuta el flujo completo (`all`) o los modos independientes (`annotate`, `buscorg`) descargando **únicamente los contenedores SIF de ese modo** (~1.18 GB y 3 SIFs en `annotate`/`buscorg` frente a 10 SIFs base en `all`, deduplicando `minimap2 2.31`, `samtools 1.23`, `flye 2.9.7` y `hifiasm 0.25.0` dentro de `autocycler.sif`), con validación automática vía `nextflow_schema.json`.
- **Captura guiada por proteínas, filtro NUMT y descarga parcial adaptativa**: enriquece lecturas con **DIAMOND `v2.2.9`** (`--append` incremental), incluye filtro conservador de NUMTs (`--filter_numts`) calibrado para preservar minicírculos y mitogenomas gigantes (~47 kb), y descarga progresiva HTTP `Range` (`1→2→5 GB`) desde ENA.
- **Ensamblaje consenso unipartito y multipartito**: usa **Autocycler** (incluyendo **Hifiasm** y **Flye** sin SIFs duplicados) preservando cromosomas circulares y minicírculos multipartitos, con inspección de grafos vía **Bandage**.
- **Medaka `v2.x`, auditoría BAM de ensamble completo y anotación dual + `.tbl`**: autodetecta modelos ONT R10.4.1/R9.4.1 (omitiendo Medaka en HiFi), audita variantes y quiebres internos por *hard-clipping* en todo el ensamble (`--curate_whole_assembly` opt-in), consolida **MITOS2 `Metazoa_RefSeq235`** + **MitoFinder** exportando `.tbl` (NCBI `table2asn`) y rota a `trnF`.
- **Completitud `BUSCOrg` (*BUSCO Organelas*) y resumen de cohorte**: evalúa genes proteicos y ARNs (DIAMOND + HMMER 3.4 + INFERNAL 1.1.5), genera mapas circulares (`gbdraw`), reportes TXT/PDF y un **resumen automático multi-muestra (`COHORT_SUMMARY`)** con alertas QC.

### Flujo Global del Pipeline
![Red de Tránsito Global de PULGA v1.3.0](docs/images/mito_metro_global.svg)

### Inicio Rápido
```bash
# 1. Instalación modular de contenedores SIF + bases de datos (Metazoa_RefSeq235 y .dmnd de Zenodo)
bash bin/download_sifs.sh --mode all         # Contenedores base (10 SIFs) + Metazoa_RefSeq235 + bases DIAMOND (.dmnd)
bash bin/download_sifs.sh --mode annotate    # Solo anotación + BUSCOrg (3 SIFs, ~1.18 GB) + Metazoa_RefSeq235 + .dmnd
bash bin/download_sifs.sh --mode buscorg     # Solo BUSCOrg (3 SIFs, ~1.18 GB) + bases DIAMOND (.dmnd)

# 2. Preparar tabla de muestras (para --mode all) o probar con -profile test
cp config/samples.example.tsv config/samples.tsv

# 3. Ejecutar el pipeline completo, un modo independiente o el perfil de prueba autocontenido
nextflow run main.nf --samples_table config/samples.tsv --outdir results -resume
nextflow run main.nf --mode annotate --fasta mi_mitogenoma.fasta --genetic_code 5
nextflow run main.nf --mode buscorg  --fasta mi_mitogenoma.fasta --buscorg_lineage auto
nextflow run main.nf -profile test -stub-run
```

### Documentación Detallada (GitHub Wiki)

| Guía | Contenido |
| :--- | :--- |
| [Instalación y Contenedores](https://github.com/aabaricalla/PULGA/wiki/ES-Instalacion-y-Contenedores) | Requisitos, instalación automática y tabla completa de contenedores SIF |
| [Entradas y Tabla de Muestras](https://github.com/aabaricalla/PULGA/wiki/ES-Entradas-y-Tabla-de-Muestras) | Esquema de `samples.tsv`, referencias por clado y descarga parcial adaptativa |
| [Parámetros y Perfiles](https://github.com/aabaricalla/PULGA/wiki/ES-Parametros-y-Perfiles) | Referencia completa de `nextflow.config`, perfiles HPC y suites de Autocycler |
| [Salidas y Entregables](https://github.com/aabaricalla/PULGA/wiki/ES-Salidas-y-Entregables) | Árbol de resultados, gráficos **BUSCOrg**, mapas `gbdraw` y reportes |
| [Flujo Técnico y Metodología](https://github.com/aabaricalla/PULGA/wiki/ES-Flujo-Tecnico-y-Metodologia) | Diagramas `nf-metro` por etapa, matriz de procesos y reglas metodológicas |
| [Bases de Datos (MITOS2 y DIAMOND)](https://github.com/aabaricalla/PULGA/wiki/ES-Bases-de-Datos-MITOS2-y-DIAMOND) | Construcción de `Metazoa_RefSeq235`, Zenodo y **DIAMOND v2.2.9 `--append`** |
| [Desarrollo, Scripts y Tests](https://github.com/aabaricalla/PULGA/wiki/ES-Desarrollo-Scripts-y-Tests) | Utilidades offline en `bin/`, suite de cohorte en `scripts/` y pruebas unitarias |
| [Licencias y Publicaciones](https://github.com/aabaricalla/PULGA/wiki/ES-Licencias-y-Publicaciones) | Licencias de todas las herramientas, notas legales y citas científicas con DOIs |

### Uso de IA

El desarrollo de **PULGA** contó con la asistencia de herramientas de Inteligencia Artificial:

- **Gemini / Antigravity** (Google) fue utilizado para la arquitectura del flujo de trabajo en Nextflow DSL2, la generación de scripts auxiliares en Python/Bash, la depuración de contenedores Singularity/HPC, el desarrollo de pruebas unitarias, la redacción de documentación bilingüe (README y Wiki) y la generación de recursos gráficos y logos.

Todo el código, la configuración y la documentación generados con asistencia de IA fueron revisados, auditados y testeados por los autores. El pipeline fue validado de extremo a extremo mediante pruebas automatizadas y genomas mitocondriales reales de nematodos (Oxford Nanopore y PacBio HiFi, arquitecturas unipartitas y multipartitas).

---

<a id="english"></a>
## English

**`PULGA` v1.3.0** (*Protein-guided Unreferenced Long-read Genome Assembler*, formerly `mito_nextflow`) is a modular **Nextflow DSL2** pipeline for *de novo* assembly, curation, dual annotation, completeness assessment, and reporting of **organellar genomes** (**unipartite and multipartite** mitogenomes and plastids) from long-read sequencing (**Oxford Nanopore** and **PacBio HiFi/CLR**).

### Key Features
- **Modular, lightweight & resumable (MitoZ-style `--mode`)**: run the full workflow (`all`) or standalone modes (`annotate`, `buscorg`) downloading **only the SIF containers required for that mode** (~1.18 GB and 3 SIFs for `annotate`/`buscorg` vs 10 core SIFs for `all`, bundling `minimap2 2.31`, `samtools 1.23`, `flye 2.9.7`, and `hifiasm 0.25.0` inside `autocycler.sif`), backed by `nextflow_schema.json`.
- **Protein-guided capture, conservative NUMT filter & adaptive partial download**: enriches reads via **DIAMOND `v2.2.9`** (`--append`), provides a calibrated NUMT filter (`--filter_numts`) that preserves minicircles and giant (~47 kb) mitogenomes, and supports progressive HTTP `Range` fetching (`1→2→5 GB`) from ENA.
- **Unipartite & multipartite consensus assembly**: powered by **Autocycler** (bundling **Hifiasm** and **Flye** without duplicate SIFs), preserving circular chromosomes and multipartite minicircles with **Bandage** graph inspection.
- **Medaka `v2.x`, whole-assembly BAM audit & dual annotation + `.tbl`**: auto-selects ONT R10.4.1/R9.4.1 models (skipping HiFi), audits whole-assembly variants and internal *hard-clipping* breakpoints (`--curate_whole_assembly` opt-in), merges **MITOS2 `Metazoa_RefSeq235`** + **MitoFinder** into NCBI `table2asn` `.tbl`, and rotates to `trnF`.
- **`BUSCOrg` (*BUSCO Organelles*) & automatic cohort summary**: scores protein-coding and RNA completeness (DIAMOND + HMMER 3.4 + INFERNAL 1.1.5), generates `gbdraw` maps, TXT/PDF reports, and a multi-sample **`COHORT_SUMMARY`** with automated QC flags.

### Global Pipeline Overview
![PULGA v1.3.0 Global Transit Network](docs/images/mito_metro_global_en.svg)

### Quick Start
```bash
# 1. Modular installation of SIF containers + reference databases (Metazoa_RefSeq235 & Zenodo .dmnd DBs)
bash bin/download_sifs.sh --mode all         # Core containers (10 SIFs) + Metazoa_RefSeq235 + DIAMOND (.dmnd) DBs
bash bin/download_sifs.sh --mode annotate    # Annotation + BUSCOrg only (3 SIFs, ~1.18 GB) + Metazoa_RefSeq235 + .dmnd
bash bin/download_sifs.sh --mode buscorg     # BUSCOrg only (3 SIFs, ~1.18 GB) + DIAMOND (.dmnd) DBs

# 2. Prepare your sample sheet (for --mode all) or run the self-contained test profile
cp config/samples.example.tsv config/samples.tsv

# 3. Run the full pipeline, a standalone lightweight mode, or the test profile
nextflow run main.nf --samples_table config/samples.tsv --outdir results -resume
nextflow run main.nf --mode annotate --fasta my_mitogenome.fasta --genetic_code 5
nextflow run main.nf --mode buscorg  --fasta my_mitogenome.fasta --buscorg_lineage auto
nextflow run main.nf -profile test -stub-run
```

### Full Documentation (GitHub Wiki)

| Guide | Contents |
| :--- | :--- |
| [Installation and Containers](https://github.com/aabaricalla/PULGA/wiki/EN-Installation-and-Containers) | Requirements, automated setup, and complete SIF container inventory |
| [Inputs and Sample Sheet](https://github.com/aabaricalla/PULGA/wiki/EN-Inputs-and-Sample-Sheet) | `samples.tsv` schema, clade fallback references, and adaptive partial downloads |
| [Parameters and Execution Profiles](https://github.com/aabaricalla/PULGA/wiki/EN-Parameters-and-Execution-Profiles) | Complete `nextflow.config` reference, HPC profiles, and Autocycler suites |
| [Outputs and Deliverables](https://github.com/aabaricalla/PULGA/wiki/EN-Outputs-and-Deliverables) | Output tree, **BUSCOrg** plots, `gbdraw` circular maps, and reports |
| [Workflow and Methodology](https://github.com/aabaricalla/PULGA/wiki/EN-Workflow-and-Methodology) | Stage-by-stage `nf-metro` views, process matrix, and methodological rules |
| [Reference Databases (MITOS2 and DIAMOND)](https://github.com/aabaricalla/PULGA/wiki/EN-Reference-Databases-MITOS2-and-DIAMOND) | `Metazoa_RefSeq235` build, Zenodo checksums, and **DIAMOND v2.2.9 `--append`** |
| [Development, Scripts and Tests](https://github.com/aabaricalla/PULGA/wiki/EN-Development-Scripts-and-Tests) | Offline utilities in `bin/`, cohort suite in `scripts/`, and unit tests |
| [Licenses and Citations](https://github.com/aabaricalla/PULGA/wiki/EN-Licenses-and-Citations) | Complete tool license matrix, legal notes, and verified scientific citations |

### Usage of AI

The development of **PULGA** was assisted by AI tools:

- **Gemini / Antigravity** (Google) was used for Nextflow DSL2 workflow architecture, code generation for helper Python/Bash scripts, container and HPC/Singularity troubleshooting, automated unit-test scaffolding, bilingual documentation (README and Wiki), and visual/logo asset generation.

All AI-assisted code, configurations, and documentation were reviewed, audited, and tested by the authors. The pipeline was validated end-to-end on automated unit tests and real nematode mitochondrial genomes (Oxford Nanopore and PacBio HiFi, unipartite and multipartite architectures).

---

## Citation / Cita

> Macchiaroli, N., Baricalla, A. A., Fernandez-Shanahan, T., Ingravidi, M. L., Sananez, I., Arce, L. F., Franchini, G., & Kamenetzky, L. (2026). *Genome skimming reveals a multipartite mitochondrial genome in the parasitic nematode Dioctophyme renale*. **BMC Genomics**. DOI: [`10.1186/s12864-026-13332-3`](https://link.springer.com/article/10.1186/s12864-026-13332-3).
>
> **Reference Databases (`Metazoa_RefSeq235` + DIAMOND)**: Zenodo DOI [`10.5281/zenodo.25141159`](https://doi.org/10.5281/zenodo.25141159).

*Extensively validated on nematode mitochondrial genomes (unipartite and multipartite) and designed for metazoan organellar genomes in general (plastid support follows the same logic and will be formally benchmarked in upcoming releases).*

## License
Distributed under the terms of the [LICENSE](LICENSE) file.
