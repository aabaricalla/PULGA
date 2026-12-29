# =============================================================================
# Dockerfile oficial de Autocycler para PULGA v1.3.0 (versiones fijadas)
# Incluye: autocycler=0.8.1, flye=2.9.7, hifiasm=0.25.0, minimap2=2.31,
#          samtools=1.23, raven, miniasm, minipolish, racon, wtdbg, myloasm, canu
# =============================================================================

FROM mambaorg/micromamba:2.0.5

RUN micromamba create -y -n autocycler -c conda-forge -c bioconda \
        python=3.11 \
        curl \
        autocycler=0.8.1 \
        flye=2.9.7 \
        hifiasm=0.25.0 \
        minimap2=2.31 \
        samtools=1.23 \
        raven-assembler \
        miniasm \
        minipolish \
        racon \
        wtdbg \
        myloasm \
        canu && \
    micromamba clean --all --yes

ENV PATH="/opt/conda/envs/autocycler/bin:$PATH"

CMD ["autocycler", "--help"]
