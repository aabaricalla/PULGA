#!/bin/bash
# =============================================================================
# bin/download_sifs.sh — Descarga modular de contenedores Singularity (PULGA v1.3.0)
# =============================================================================
# Uso:
#   bash bin/download_sifs.sh                        # Descarga modo 'all' (completo deduplicado)
#   bash bin/download_sifs.sh --mode annotate        # Solo lo necesario para anotar + alineamiento + BUSCOrg (~1.66 GB)
#   bash bin/download_sifs.sh --mode annotate --with-mitofinder  # Incluye MitoFinder (~3.64 GB)
#   bash bin/download_sifs.sh --mode buscorg         # Solo BUSCOrg (3 SIFs, ~1.18 GB)
#   bash bin/download_sifs.sh --mode assemble        # Solo captura + ensamblaje (~1.88 GB)
#   bash bin/download_sifs.sh --mode visualize       # Solo visualización gbdraw (~0.53 GB)
#   bash bin/download_sifs.sh --mode annotate --check # Verifica solo los SIFs del modo elegido
#   bash bin/download_sifs.sh diamond                # Descarga solo una imagen específica
#
# Compatible con Singularity y Apptainer.
# =============================================================================
set -euo pipefail

# ── Resolver rutas relativas al proyecto ─────────────────────────────────────
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_DIR="$(cd "$SCRIPT_DIR/.." && pwd)"
SIF_DIR="${SIF_DIR:-$PROJECT_DIR/resources/singularity}"

# Directorio central para guardar los SIFs (por defecto es SIF_DIR, configurable por la variable SIF_CACHE)
SIF_CACHE_DIR="${SIF_CACHE:-$SIF_DIR}"
MITOS_REFDIR="${MITOS_REFDIR:-$PROJECT_DIR/resources/mitos_db}"
MITOS_REFSEQVER="${MITOS_REFSEQVER:-Metazoa_RefSeq235}"
DIAMOND_DB_DIR="${DIAMOND_DB_DIR:-$PROJECT_DIR/resources/databases}"

# URLs y checksums SHA-256 de las bases de datos en Zenodo (DOI: 10.5281/zenodo.25141160; Concept DOI: 10.5281/zenodo.25141159)
MITOS_REFSEQ235_URL="${MITOS_REFSEQ235_URL:-https://zenodo.org/api/records/25141160/files/Metazoa_RefSeq235.tar.gz/content}"
MITOS_REFSEQ235_SHA256="${MITOS_REFSEQ235_SHA256:-d8100b8493bb76cfad5ba718906f8ce445e5034a58a5f2bc71d7f6b8aaead725}"
DIAMOND_DBS_URL="${DIAMOND_DBS_URL:-https://zenodo.org/api/records/25141160/files/nematoda_clade_diamond_dbs.tar.gz/content}"
DIAMOND_DBS_SHA256="${DIAMOND_DBS_SHA256:-f4c2bdc7ff3494d3df03b626445f4923f395460b7d587fd8800148fe145e4649}"
ZENODO_UA="PULGA/1.3.0 (https://github.com/aabaricalla/PULGA)"

# ── Auto-detectar Singularity o Apptainer ────────────────────────────────────
RUNNER=""
if command -v singularity &>/dev/null; then
    RUNNER="singularity"
elif command -v apptainer &>/dev/null; then
    RUNNER="apptainer"
else
    echo "ERROR: No se encontró 'singularity' ni 'apptainer' en el PATH."
    echo "Instala uno de los dos antes de ejecutar este script."
    echo "  - Singularity: https://docs.sylabs.io/guides/latest/user-guide/"
    echo "  - Apptainer:   https://apptainer.org/docs/user/latest/"
    exit 1
fi
echo "Usando: $RUNNER ($(command -v $RUNNER))"

# ── Definir imágenes Docker → SIF (deduplicado: autocycler incluye minimap2 2.31, samtools 1.23, flye 2.9.7 y hifiasm 0.25.0) ──
declare -A images
images[diamond]="docker://quay.io/biocontainers/diamond:2.2.9--he361c42_0"
images[autocycler]="docker://agus3260/autocycler@sha256:d8d160f4e8641cc06591f99d5c2a14db0256578cfeec3697293cd57239485ea7"
images[sra_tools]="docker://quay.io/biocontainers/sra-tools:3.1.1--h4304569_0"
images[matplotlib]="docker://quay.io/biocontainers/matplotlib:3.5.1"
images[mitos]="docker://quay.io/biocontainers/mitos:2.1.10--pyhdfd78af_0"
images[gbdraw]="docker://quay.io/biocontainers/gbdraw:0.11.0--pyhdfd78af_0"
images[medaka]="docker://quay.io/biocontainers/medaka:2.0.1--py311hfd2b166_0"
images[bandage]="docker://quay.io/biocontainers/bandage:0.8.1--hb59a952_0"
images[enadownloader]="docker://quay.io/sangerpathogens/enadownloader:v2.3.5-4ac05c8f"
images[mummer4]="docker://quay.io/biocontainers/mummer4:4.0.0--pl5321h9948957_0"

# Imágenes opcionales bajo demanda (--with-mitofinder / --with-nanoplot / --with-nucdiff o invocación directa)
declare -A optional_images
optional_images[mitohifi-ont]="docker://agus3260/mitohifi@sha256:66656c777b8f41c537ef474c8ed94b9e9620001eadd52b75699b292c73b1e05a"
optional_images[nanoplot]="docker://quay.io/biocontainers/nanoplot:1.42.0--pyhdfd78af_0"
optional_images[nucdiff]="docker://quay.io/biocontainers/nucdiff:2.0.3--pyh864c0ab_1"

# ── Parsear argumentos CLI ───────────────────────────────────────────────────
MODE="all"
CHECK_ONLY=false
WITH_MITOFINDER=false
WITH_NANOPLOT=false
WITH_NUCDIFF=false
FORCE_REFRESH=false
SINGLE_TARGET=""

while [[ $# -gt 0 ]]; do
    case "$1" in
        --mode)
            MODE="${2:-all}"
            shift 2
            ;;
        --check)
            CHECK_ONLY=true
            shift
            ;;
        --with-mitofinder)
            WITH_MITOFINDER=true
            shift
            ;;
        --with-nanoplot)
            WITH_NANOPLOT=true
            shift
            ;;
        --with-nucdiff)
            WITH_NUCDIFF=true
            shift
            ;;
        --refresh)
            FORCE_REFRESH=true
            shift
            ;;
        -h|--help)
            echo "Uso: bash bin/download_sifs.sh [--mode all|annotate|buscorg] [--with-mitofinder] [--with-nanoplot] [--with-nucdiff] [--refresh] [--check] [imagen]"
            exit 0
            ;;
        *)
            SINGLE_TARGET="$1"
            shift
            ;;
    esac
done

# ── Resolver lista de SIFs y necesidad de DBs según --mode ───────────────────
NEED_MITOS_DB=true
NEED_DIAMOND_DB=true

if [[ -n "$SINGLE_TARGET" ]]; then
    if [[ -n "${images[$SINGLE_TARGET]+x}" ]]; then
        names=("$SINGLE_TARGET")
    elif [[ -n "${optional_images[$SINGLE_TARGET]+x}" ]]; then
        images[$SINGLE_TARGET]="${optional_images[$SINGLE_TARGET]}"
        names=("$SINGLE_TARGET")
    else
        echo "ERROR: Imagen '$SINGLE_TARGET' no reconocida."
        echo "Imágenes disponibles: ${!images[*]} ${!optional_images[*]}"
        exit 1
    fi
    NEED_MITOS_DB=false
    NEED_DIAMOND_DB=false
else
    case "$MODE" in
        buscorg)
            names=(diamond matplotlib mitos)
            NEED_MITOS_DB=false
            NEED_DIAMOND_DB=true
            ;;
        annotate)
            names=(diamond matplotlib mitos)
            NEED_MITOS_DB=true
            NEED_DIAMOND_DB=true
            ;;
        all)
            names=($(echo "${!images[@]}" | tr ' ' '\n' | sort))
            if [[ "$WITH_MITOFINDER" == "true" ]]; then
                images[mitohifi-ont]="${optional_images[mitohifi-ont]}"
                names+=(mitohifi-ont)
            fi
            if [[ "$WITH_NANOPLOT" == "true" ]]; then
                images[nanoplot]="${optional_images[nanoplot]}"
                names+=(nanoplot)
            fi
            if [[ "$WITH_NUCDIFF" == "true" ]]; then
                images[nucdiff]="${optional_images[nucdiff]}"
                names+=(nucdiff)
            fi
            NEED_MITOS_DB=true
            NEED_DIAMOND_DB=true
            ;;
        *)
            echo "ERROR: Modo '$MODE' no reconocido. Modos válidos: all, annotate, buscorg"
            exit 1
            ;;
    esac
fi

# ── Crear directorio de destino ──────────────────────────────────────────────
mkdir -p "$SIF_DIR"
mkdir -p "$SIF_CACHE_DIR"

# ── Modo --check: solo reportar estado del modo elegido ──────────────────────
if [[ "$CHECK_ONLY" == "true" ]]; then
    echo ""
    echo "Estado de contenedores en: $SIF_DIR (modo: $MODE)"
    echo "─────────────────────────────────────────────────"
    missing=0
    for name in "${names[@]}"; do
        sif_path="$SIF_DIR/${name}.sif"
        uri_stamp="$SIF_DIR/${name}.sif.uri"
        expected_uri="${images[$name]}"
        if [ -s "$sif_path" ]; then
            size=$(du -h "$sif_path" | cut -f1)
            if [ -f "$uri_stamp" ] && [ "$(cat "$uri_stamp" 2>/dev/null)" != "$expected_uri" ]; then
                echo "  ! ${name}.sif ($size) — DESACTUALIZADO (esperado: $expected_uri; ejecuta con --refresh)"
            else
                echo "  ✓ ${name}.sif ($size)"
            fi
        else
            echo "  ✗ ${name}.sif — FALTA (o está vacío)"
            missing=$((missing + 1))
        fi
    done
    echo "─────────────────────────────────────────────────"
    if [[ "$NEED_MITOS_DB" == "true" ]]; then
        mitos_db="$MITOS_REFDIR/$MITOS_REFSEQVER"
        if [ -d "$mitos_db" ]; then
            echo "  ✓ MITOS2 DB ($MITOS_REFSEQVER)"
        else
            echo "  ✗ MITOS2 DB ($MITOS_REFSEQVER) — FALTA en $mitos_db"
            missing=$((missing + 1))
        fi
    fi
    if [[ "$NEED_DIAMOND_DB" == "true" ]]; then
        if [ -s "$DIAMOND_DB_DIR/nematoda_all_clades_pcgs.dmnd" ]; then
            echo "  ✓ DIAMOND DBs (nematoda_all_clades_pcgs.dmnd)"
        else
            echo "  ✗ DIAMOND DBs — FALTA en $DIAMOND_DB_DIR"
            missing=$((missing + 1))
        fi
    fi
    echo "─────────────────────────────────────────────────"
    if [ "$missing" -gt 0 ]; then
        echo "$missing recurso(s) faltante(s) para modo '$MODE'. Ejecuta: bash bin/download_sifs.sh --mode $MODE"
        exit 1
    else
        echo "Todos los recursos para modo '$MODE' están descargados."
        exit 0
    fi
fi

echo ""
echo "Modo de instalación: $MODE"
echo "Directorio de destino: $SIF_DIR"
echo "Imágenes a procesar: ${#names[@]} (${names[*]})"
echo ""

downloaded=0
skipped=0
failed=0

for name in "${names[@]}"; do
    cache_sif_path="$SIF_CACHE_DIR/${name}.sif"
    project_sif_path="$SIF_DIR/${name}.sif"
    docker_uri="${images[$name]}"

    # 1. Asegurar que la imagen existe en el caché central (descarga atómica vía .tmp + sello .uri)
    uri_stamp="${cache_sif_path}.uri"
    if [ -s "$cache_sif_path" ] && [ "$FORCE_REFRESH" != "true" ]; then
        echo "[CACHE] ${name}.sif ya existe en el directorio central: $SIF_CACHE_DIR"
        skipped=$((skipped + 1))
    else
        pulled_ok=false
        if [ "$name" = "enadownloader" ] && [ -d "/software/pathogen" ]; then
            found_sif=$(find /software/pathogen -name "*enadownload*.sif" 2>/dev/null | head -n 1 || true)
            if [ -n "$found_sif" ] && [ -s "$found_sif" ]; then
                echo "[LOCAL] Encontrado SIF en Farm: $found_sif -> copiando a $cache_sif_path..."
                tmp_sif="${cache_sif_path}.tmp.$$"
                if cp -L "$found_sif" "$tmp_sif" && mv -f "$tmp_sif" "$cache_sif_path"; then
                    printf '%s\n' "$docker_uri" > "$uri_stamp"
                    downloaded=$((downloaded + 1))
                    pulled_ok=true
                else
                    rm -f "$tmp_sif"
                fi
            fi
        fi

        if [ "$pulled_ok" = "false" ]; then
            echo "[PULL] Descargando ${name} desde ${docker_uri} hacia ${cache_sif_path}..."
            tmp_sif="${cache_sif_path}.tmp.$$"
            rm -f "$tmp_sif"
            if $RUNNER pull "$tmp_sif" "$docker_uri" && [ -s "$tmp_sif" ]; then
                mv -f "$tmp_sif" "$cache_sif_path"
                printf '%s\n' "$docker_uri" > "$uri_stamp"
                echo "[OK]   ${name}.sif descargado correctamente."
                downloaded=$((downloaded + 1))
            else
                rm -f "$tmp_sif"
                echo "[FAIL] Error al descargar ${name}.sif"
                failed=$((failed + 1))
                continue
            fi
        fi
    fi

    # 2. Crear softlink en el proyecto si la ruta del proyecto es diferente al caché
    if [ "$SIF_CACHE_DIR" != "$SIF_DIR" ]; then
        if [ -f "$project_sif_path" ] && [ ! -L "$project_sif_path" ]; then
            echo "[INFO] Ya existe un archivo físico de ${name}.sif en el proyecto, se mantiene."
        else
            echo "[LINK] Creando softlink para ${name}.sif en el proyecto..."
            ln -sfn "$cache_sif_path" "$project_sif_path"
        fi
    fi
done

# ── Descarga de la base de datos de referencia de MITOS2 (solo si el modo la requiere) ──
if [[ "$NEED_MITOS_DB" == "true" ]]; then
    MITOS_DB_DIR="$MITOS_REFDIR"
    MITOS_DB_MARKER="$MITOS_DB_DIR/$MITOS_REFSEQVER"

    echo ""
    echo "── Base de datos MITOS2 ($MITOS_REFSEQVER) ──────────────────────────"

    if [ -d "$MITOS_DB_MARKER" ]; then
        echo "[SKIP] Base de datos MITOS2 ($MITOS_REFSEQVER) ya existe en: $MITOS_DB_MARKER"
    elif [ "$MITOS_REFSEQVER" = "Metazoa_RefSeq235" ]; then
        if [ -n "$MITOS_REFSEQ235_URL" ]; then
            echo "[DOWNLOAD] Descargando Metazoa_RefSeq235 desde: $MITOS_REFSEQ235_URL ..."
            mkdir -p "$MITOS_DB_DIR"
            tmp_tgz="$MITOS_DB_DIR/Metazoa_RefSeq235.tar.gz.$$"
            if curl -L -f -A "$ZENODO_UA" -o "$tmp_tgz" "$MITOS_REFSEQ235_URL"; then
                if command -v sha256sum >/dev/null 2>&1 && [ -n "$MITOS_REFSEQ235_SHA256" ]; then
                    got_sha=$(sha256sum "$tmp_tgz" | awk '{print $1}')
                    if [ "$got_sha" != "$MITOS_REFSEQ235_SHA256" ]; then
                        echo "[FAIL] Checksum SHA-256 inválido para Metazoa_RefSeq235.tar.gz (esperado: $MITOS_REFSEQ235_SHA256, obtenido: $got_sha)."
                        rm -f "$tmp_tgz"
                        failed=$((failed + 1))
                    else
                        echo "[OK]   Checksum SHA-256 verificado."
                    fi
                fi
                if [ -f "$tmp_tgz" ] && tar -xzf "$tmp_tgz" -C "$MITOS_DB_DIR"; then
                    rm -f "$tmp_tgz"
                    if [ -d "$MITOS_DB_MARKER" ]; then
                        echo "[OK] Base de datos MITOS2 (Metazoa_RefSeq235) instalada en: $MITOS_DB_MARKER"
                    else
                        echo "[WARN] Archivo extraído pero no se encontró $MITOS_REFSEQVER/."
                        failed=$((failed + 1))
                    fi
                elif [ -f "$tmp_tgz" ]; then
                    rm -f "$tmp_tgz"
                    echo "[FAIL] Error al extraer Metazoa_RefSeq235.tar.gz."
                    failed=$((failed + 1))
                fi
            else
                rm -f "$tmp_tgz"
                echo "[FAIL] Error al descargar Metazoa_RefSeq235.tar.gz desde $MITOS_REFSEQ235_URL."
                failed=$((failed + 1))
            fi
        else
            echo "[WARN] La base MITOS2 'Metazoa_RefSeq235' no existe en '$MITOS_DB_MARKER' y MITOS_REFSEQ235_URL no está configurada."
            echo "       Consulta docs/MITOS2_REFSEQ235_DB.md o ejecuta con MITOS_REFSEQ235_URL=<URL_ZENODO> bash bin/download_sifs.sh"
            failed=$((failed + 1))
        fi
    elif [ "$MITOS_REFSEQVER" = "refseq81m" ]; then
        MITOS_DB_URL="https://zenodo.org/record/4284483/files/hmm_binary.zip"
        echo "[DOWNLOAD] Descargando base de datos MITOS2 (refseq81m) desde Zenodo..."
        mkdir -p "$MITOS_DB_DIR"
        if ! command -v unzip >/dev/null 2>&1; then
            echo "[FAIL] 'unzip' no está instalado; no se puede extraer la base MITOS2."
            failed=$((failed + 1))
        else
            tmp_zip="$MITOS_DB_DIR/hmm_binary.zip.$$"
            if curl -L -f -o "$tmp_zip" "$MITOS_DB_URL" && unzip -q -o "$tmp_zip" -d "$MITOS_DB_DIR"; then
                rm -f "$tmp_zip"
                if [ -d "$MITOS_DB_MARKER" ]; then
                    echo "[OK] Base de datos MITOS2 instalada en: $MITOS_DB_MARKER"
                else
                    echo "[WARN] Se descargó el archivo pero no se encontró $MITOS_REFSEQVER/."
                    failed=$((failed + 1))
                fi
            else
                rm -f "$tmp_zip"
                echo "[FAIL] Error al descargar o extraer la base de datos MITOS2."
                failed=$((failed + 1))
            fi
        fi
    else
        echo "[WARN] La base MITOS2 '$MITOS_REFSEQVER' no existe en '$MITOS_DB_MARKER'."
        echo "       Instala o enlaza '$MITOS_REFSEQVER' en '$MITOS_DB_DIR' (o usa --mitos_refseqver refseq81m)."
        failed=$((failed + 1))
    fi

fi

# ── Descarga de bases DIAMOND por clado (solo si el modo las requiere) ───────
if [[ "$NEED_DIAMOND_DB" == "true" ]] && [ -n "$DIAMOND_DBS_URL" ] && [ ! -s "$DIAMOND_DB_DIR/nematoda_all_clades_pcgs.dmnd" ]; then
        echo ""
        echo "── Bases proteicas DIAMOND por clado (compatible con DIAMOND v2.2.9) ──"
        mkdir -p "$DIAMOND_DB_DIR"
        tmp_dmnd="$DIAMOND_DB_DIR/nematoda_clade_diamond_dbs.tar.gz.$$"
        if curl -L -f -A "$ZENODO_UA" -o "$tmp_dmnd" "$DIAMOND_DBS_URL"; then
            if command -v sha256sum >/dev/null 2>&1 && [ -n "$DIAMOND_DBS_SHA256" ]; then
                got_sha=$(sha256sum "$tmp_dmnd" | awk '{print $1}')
                if [ "$got_sha" != "$DIAMOND_DBS_SHA256" ]; then
                    echo "[FAIL] Checksum SHA-256 inválido para nematoda_clade_diamond_dbs.tar.gz."
                    rm -f "$tmp_dmnd"
                    failed=$((failed + 1))
                else
                    echo "[OK]   Checksum SHA-256 verificado."
                fi
            fi
            if [ -f "$tmp_dmnd" ] && tar -xzf "$tmp_dmnd" -C "$DIAMOND_DB_DIR"; then
                rm -f "$tmp_dmnd"
                echo "[OK] Bases DIAMOND instaladas en: $DIAMOND_DB_DIR"
            elif [ -f "$tmp_dmnd" ]; then
                rm -f "$tmp_dmnd"
                echo "[FAIL] Error al extraer nematoda_clade_diamond_dbs.tar.gz."
                failed=$((failed + 1))
            fi
        else
            rm -f "$tmp_dmnd"
            echo "[FAIL] Error al descargar nematoda_clade_diamond_dbs.tar.gz."
            failed=$((failed + 1))
        fi
fi

# ── Resumen final ────────────────────────────────────────────────────────────
echo ""
echo "═══════════════════════════════════════════════════"
echo "Resumen SIFs: $downloaded descargados, $skipped existentes, $failed fallidos"
echo "═══════════════════════════════════════════════════"

if [ "$failed" -gt 0 ]; then
    echo "ADVERTENCIA: Algunas descargas fallaron. Revisa tu conexión e intenta de nuevo."
    exit 1
fi

echo "Todos los recursos están listos."
