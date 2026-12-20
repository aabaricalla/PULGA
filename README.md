<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/images/logo/pulga_horizontal_dark.svg">
    <source media="(prefers-color-scheme: light)" srcset="docs/images/logo/pulga_horizontal_light.svg">
    <img alt="PULGA — Protein-guided Unreferenced Long-read Genome Assembler" src="docs/images/logo/pulga_horizontal_light.svg" width="620">
  </picture>
</p>

<p align="center">
  <a href="https://www.nextflow.io/"><img src="https://img.shields.io/badge/nextflow%20DSL2-%E2%89%A524.04.0-23aa62.svg" alt="Nextflow DSL2"></a>
  <a href="nextflow.config"><img src="https://img.shields.io/badge/version-1.2.0-74ACDF.svg" alt="Version 1.2.0"></a>
  <a href="bin/download_sifs.sh"><img src="https://img.shields.io/badge/containers-Singularity%20%7C%20Apptainer%20%7C%20Docker-1E4E8C.svg" alt="Containers"></a>
  <a href="https://doi.org/10.5281/zenodo.25141159"><img src="https://zenodo.org/badge/DOI/10.5281/zenodo.25141159.svg" alt="Zenodo DOI"></a>
  <a href="https://github.com/aabaricalla/PULGA/wiki"><img src="https://img.shields.io/badge/docs-GitHub%20Wiki-000000.svg" alt="GitHub Wiki"></a>
</p>

<p align="center">
  <strong>Laboratorio de Genómica y Bioinformática de Patógenos</strong> · Instituto de Biociencias, Biotecnología y Biología Traslacional (<strong>iB3</strong>), FCEN-UBA / CONICET<br>
  <a href="#español">Español</a> · <a href="#english">English</a> · <a href="https://github.com/aabaricalla/PULGA/wiki">Documentación Completa (Wiki)</a>
</p>

---

<a id="español"></a>
## Español

**`PULGA` v1.2.0** (*Protein-guided Unreferenced Long-read Genome Assembler*, anteriormente `mito_nextflow`) es un pipeline modular en **Nextflow DSL2** para el ensamblaje *de novo*, curación, anotación dual, evaluación de completitud y reporte de **genomas organelares** (mitogenomas y plástidos, **unipartitos y multipartitos**) a partir de lecturas largas (**Oxford Nanopore** y **PacBio HiFi/CLR**).

### Características Clave
- **Autocontenido y reanudable (`Nextflow DSL2`)**: ejecuta con **Singularity/Apptainer** o **Docker** sin instalaciones manuales y reanuda corridas con `-resume`.
- **Captura guiada por proteínas y descarga parcial adaptativa**: enriquece lecturas organelares con **DIAMOND `v2.2.9`** (con soporte `--append` incremental) y permite descarga progresiva HTTP `Range` (`1→2→5 GB`) desde ENA deteniéndose al alcanzar la profundidad objetivo.
- **Ensamblaje consenso unipartito y multipartito**: usa **Autocycler** (con soporte alternativo para **Hifiasm** y **Flye**) preservando cromosomas circulares y minicírculos multipartitos, con inspección de grafos vía **Bandage**.
- **Pulido, curación BAM y anotación dual**: combina pulido con **Medaka**, reparación de homopolímeros respaldada por pileup BAM (`VCFv4.2`), anotación dual (**MITOS2 `Metazoa_RefSeq235`** + **MitoFinder**) y rotación orientada a `trnF`.
- **Completitud `BUSCOrg` (*BUSCO Organelas*) y entregables de publicación**: evalúa genes proteicos y ARNs (DIAMOND + HMMER 3.4 + INFERNAL 1.1.5), genera mapas circulares (`gbdraw`), genómica comparada (`minimap2`, `dnadiff`, `NucDiff`) y reporte consolidado TXT/PDF.

### Flujo Global del Pipeline
![Red de Tránsito Global de PULGA v1.2.0](docs/images/mito_metro_global.svg)

### Inicio Rápido
```bash
# 1. Descargar contenedores SIF y bases de referencia (Zenodo + verificación SHA-256)
bash bin/download_sifs.sh

# 2. Preparar tabla de muestras
cp config/samples.example.tsv config/samples.tsv

# 3. Ejecutar el pipeline (Singularity por defecto; usar -profile docker / slurm / lsf según entorno)
nextflow run main.nf --samples_table config/samples.tsv --outdir results -resume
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

---

<a id="english"></a>
## English

**`PULGA` v1.2.0** (*Protein-guided Unreferenced Long-read Genome Assembler*, formerly `mito_nextflow`) is a modular **Nextflow DSL2** pipeline for *de novo* assembly, curation, dual annotation, completeness assessment, and reporting of **organellar genomes** (**unipartite and multipartite** mitogenomes and plastids) from long-read sequencing (**Oxford Nanopore** and **PacBio HiFi/CLR**).

### Key Features
- **Self-contained & resumable (`Nextflow DSL2`)**: runs via **Singularity/Apptainer** or **Docker** with zero manual tool installs and full `-resume` checkpointing.
- **Protein-guided capture & adaptive partial download**: enriches organellar reads with **DIAMOND `v2.2.9`** (including incremental `--append` DB updates) and supports progressive HTTP `Range` fetching (`1→2→5 GB`) from ENA with depth-based early stopping.
- **Unipartite & multipartite consensus assembly**: powered by **Autocycler** (plus **Hifiasm** and **Flye** options), preserving both circular chromosomes and multipartite minicircles with **Bandage** graph inspection.
- **Polishing, BAM curation & dual annotation**: integrates **Medaka** polishing, read-backed homopolymer frameshift repair (`VCFv4.2`), complementary annotation (**MITOS2 `Metazoa_RefSeq235`** + **MitoFinder**), and `trnF`-oriented rotation.
- **`BUSCOrg` (*BUSCO Organelles*) & publication deliverables**: assesses protein-coding and RNA completeness (DIAMOND + HMMER 3.4 + INFERNAL 1.1.5), generates `gbdraw` circular maps, comparative genomics (`minimap2`, `dnadiff`, `NucDiff`), and consolidated TXT/PDF reports.

### Global Pipeline Overview
![PULGA v1.2.0 Global Transit Network](docs/images/mito_metro_global_en.svg)

### Quick Start
```bash
# 1. Download SIF containers and reference databases (Zenodo + SHA-256 verification)
bash bin/download_sifs.sh

# 2. Prepare your sample sheet
cp config/samples.example.tsv config/samples.tsv

# 3. Run the pipeline (Singularity default; use -profile docker / slurm / lsf as needed)
nextflow run main.nf --samples_table config/samples.tsv --outdir results -resume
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

---

## Citation / Cita

> Macchiaroli, N., Baricalla, A. A., Fernandez-Shanahan, T., Ingravidi, M. L., Sananez, I., Arce, L. F., Franchini, G., & Kamenetzky, L. (2026). *Genome skimming reveals a multipartite mitochondrial genome in the parasitic nematode Dioctophyme renale*. **BMC Genomics**. DOI: [`10.1186/s12864-026-13332-3`](https://link.springer.com/article/10.1186/s12864-026-13332-3).
>
> **Reference Databases (`Metazoa_RefSeq235` + DIAMOND)**: Zenodo DOI [`10.5281/zenodo.25141159`](https://doi.org/10.5281/zenodo.25141159).

*Extensively validated on nematode mitochondrial genomes (unipartite and multipartite) and designed for metazoan organellar genomes in general (plastid support follows the same logic and will be formally benchmarked in upcoming releases).*

## License
Distributed under the terms of the [LICENSE](LICENSE) file.
