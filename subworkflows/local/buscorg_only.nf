// =============================================================================
// subworkflows/local/buscorg_only.nf (PULGA v1.3.0)
// Modo ligero --mode buscorg: evalúa completitud BUSCOrg sobre cualquier FASTA
// Requiere solo 3 SIFs: mitos.sif, diamond.sif, matplotlib.sif (~1.18 GB)
// =============================================================================

include { BUSCORG_PREPARE_CANDIDATES;
          BUSCORG_DIAMOND_SEARCH;
          BUSCORG_EVALUATE;
          BUSCORG_PLOT } from '../../modules/local/buscorg'

workflow BUSCORG_ONLY {
    take:
        ch_buscorg_base // tuple(meta, path(fasta), path(peptides_or_empty))
        diamond_db_file // path(diamond_db)

    main:
        BUSCORG_PREPARE_CANDIDATES(ch_buscorg_base)
        ch_dmnd_in = BUSCORG_PREPARE_CANDIDATES.out.candidates
            .combine(diamond_db_file)
            .map { meta, cand_faa, db -> tuple(meta, cand_faa, db) }
        BUSCORG_DIAMOND_SEARCH(ch_dmnd_in)
        ch_eval_in = ch_buscorg_base.join(BUSCORG_DIAMOND_SEARCH.out.hits)
        BUSCORG_EVALUATE(ch_eval_in)
        BUSCORG_PLOT(BUSCORG_EVALUATE.out.results.map { meta, txt, tsv, js -> tuple(meta, js) })

    emit:
        results = BUSCORG_EVALUATE.out.results
        plots   = BUSCORG_PLOT.out.plots
}
