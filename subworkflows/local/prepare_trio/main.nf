include { PREPARE_REFERENCE } from '../../../modules/local/prepare_reference'
include { PREPARE_SAMPLE    } from '../../../modules/local/prepare_sample'
include { NORMALIZE_SM      } from '../../../modules/local/normalize_sm'
include { RENAME_SAMPLE     } from '../../../modules/local/rename_sample'

workflow PREPARE_TRIO {
    take:
    samples
    fasta

    main:
    PREPARE_REFERENCE(fasta)
    ref = PREPARE_REFERENCE.out.reference.first()
    PREPARE_SAMPLE(samples, ref)
    modes = PREPARE_SAMPLE.out.vcf.branch { meta, vcf, index ->
        sm: meta.type == 'sm'
        sv: meta.type == 'sv'
    }
    NORMALIZE_SM(modes.sm, ref)
    RENAME_SAMPLE(NORMALIZE_SM.out.vcf.mix(modes.sv))
    ordered = RENAME_SAMPLE.out.vcf
        .map { meta, vcf, index -> tuple(meta.id, meta, vcf, index) }
        .groupTuple(by: 0, size: 3)
        .map { id, metas, vcfs, indices ->
            def roles = ['mother', 'father', 'child']
            if (metas.collect { it.role }.sort() != roles.sort(false)) error "Invalid roles for ${id}"
            def order = roles.collect { role -> metas.findIndexOf { it.role == role } }
            def meta = metas[0].findAll { key, value -> !(key in ['role']) }
            tuple(meta, order.collect { vcfs[it] }, order.collect { indices[it] })
        }

    emit:
    versions  = PREPARE_SAMPLE.out.versions.mix(NORMALIZE_SM.out.versions, RENAME_SAMPLE.out.versions)
    reference_versions = PREPARE_REFERENCE.out.versions
    reference = ref
    samples   = RENAME_SAMPLE.out.vcf
    trios     = ordered
    mappings  = PREPARE_SAMPLE.out.mapping
}
