// =============================================================================
// subworkflows/local/annotate_only.nf (PULGA v1.3.0)
// Modo ligero --mode annotate: MITOS2 -> MERGE + .tbl -> ROTATE (trnF)
// -> CHECK_GENE_ORDER -> BUSCOrg (sin ensambladores ni Medaka)
// =============================================================================

include { ANNOTATE_ASSEMBLY } from '../../modules/local/mitos'
include { ROTATE_ASSEMBLY   } from '../../modules/local/rotate_and_shift'
include { CHECK_GENE_ORDER  } from '../../modules/local/gene_order'
include { MERGE_ANNOTATIONS } from '../../modules/local/merge_annotations'
include { BUSCORG_ONLY      } from './buscorg_only'

workflow ANNOTATE_ONLY {
    take:
        ch_fasta_meta   // tuple(meta, path(fasta))
        diamond_db_file // path(diamond_db)

    main:
        ANNOTATE_ASSEMBLY(ch_fasta_meta)

        if (params.merge_annotations) {
            ch_merge_in = ANNOTATE_ASSEMBLY.out.annotation.map { meta, bed, gff, gb ->
                tuple(meta, gff, file("NO_FILE"))
            }
            MERGE_ANNOTATIONS(ch_merge_in)
        }

        ch_rot_in = ch_fasta_meta
            .join(ANNOTATE_ASSEMBLY.out.annotation)
            .map { meta, fa, bed, gff, gb -> tuple(meta, fa, bed, gff, gb) }
        ROTATE_ASSEMBLY(ch_rot_in)

        CHECK_GENE_ORDER(ROTATE_ASSEMBLY.out.rotated.map { meta, fa, bed, gff, gb -> tuple(meta, bed) })

        if (params.enable_buscorg) {
            ch_buscorg_in = ROTATE_ASSEMBLY.out.rotated
                .map { meta, fa, bed, gff, gb -> tuple(meta, fa) }
                .join(ROTATE_ASSEMBLY.out.peptides)
            BUSCORG_ONLY(ch_buscorg_in, diamond_db_file)
        }

    emit:
        rotated = ROTATE_ASSEMBLY.out.rotated
}
