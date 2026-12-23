// =============================================================================
// subworkflows/local/annotate_only.nf (PULGA v1.3.0)
// Modo ligero --mode annotate: MITOS2 -> PLOT_MITOS -> MERGE + .tbl ->
// ROTATE (trnF) -> CHECK_GENE_ORDER -> BUSCOrg (solo 3 SIFs: mitos, diamond, matplotlib)
// =============================================================================

include { ANNOTATE_ASSEMBLY;
          PLOT_MITOS_ANNOTATION } from '../../modules/local/mitos'
include { ROTATE_ASSEMBLY       } from '../../modules/local/rotate_and_shift'
include { CHECK_GENE_ORDER      } from '../../modules/local/gene_order'
include { MERGE_ANNOTATIONS     } from '../../modules/local/merge_annotations'
include { BUSCORG_ONLY          } from './buscorg_only'

workflow ANNOTATE_ONLY {
    take:
        ch_fasta_meta   // tuple(meta, path(fasta))
        diamond_db_file // path(diamond_db)

    main:
        def no_file = file("${projectDir}/resources/NO_FILE")
        ANNOTATE_ASSEMBLY(ch_fasta_meta)
        PLOT_MITOS_ANNOTATION(
            ANNOTATE_ASSEMBLY.out.annotation.map { meta, fa, bed, gff, gb, seq, pep -> tuple(meta, fa, bed) }
        )

        if (params.merge_annotations) {
            ch_merge_in = ANNOTATE_ASSEMBLY.out.annotation.map { meta, fa, bed, gff, gb, seq, pep ->
                tuple(meta, gff, no_file)
            }
            MERGE_ANNOTATIONS(ch_merge_in)
        }

        ROTATE_ASSEMBLY(ANNOTATE_ASSEMBLY.out.annotation)

        CHECK_GENE_ORDER(
            ROTATE_ASSEMBLY.out.rotated.map { meta, fa, bed, gff, gb -> tuple(meta, gff) }
        )

        if (params.enable_buscorg) {
            ch_buscorg_in = ROTATE_ASSEMBLY.out.rotated
                .map { meta, fa, bed, gff, gb -> tuple(meta, fa) }
                .join(ROTATE_ASSEMBLY.out.peptides_meta)
            BUSCORG_ONLY(ch_buscorg_in, diamond_db_file)
        }

    emit:
        rotated = ROTATE_ASSEMBLY.out.rotated
}
