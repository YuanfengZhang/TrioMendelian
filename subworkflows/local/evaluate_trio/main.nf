include { ASSESS_CONSISTENCY } from '../../../modules/local/assess_consistency'
include { STRATIFY_COUNT } from '../../../modules/local/stratify_count'
include { SUMMARY  } from '../../../modules/local/summary'

workflow EVALUATE_TRIO {
    take:
    results
    original
    parBeds
    tools
    mergers
    index

    main:
    // Each analysis has one original and multiple tool results: keyed one-to-many.
    contexts = results.map { meta, vcf -> tuple(meta.id, meta, vcf) }
        .combine(original.map { meta, vcf -> tuple(meta.id, vcf) }, by: 0)
        .map { id, meta, vcf, originalVcf -> tuple(meta, vcf, originalVcf) }
    ASSESS_CONSISTENCY(contexts, parBeds)
    if (params.stratification != null) {
        def unchanged = results.filter { meta, nativeResult -> !(meta.tool == 'vbt' && meta.miss_as_ref) }.map { meta, nativeResult ->
            def children = meta.tool == 'vbt' ? nativeResult.listFiles().findAll { it.name.endsWith('_child_xy.vcf') } : []
            if (meta.tool == 'vbt' && children.size() != 1) error "Expected one native child XY file for ${meta.id}"
            tuple([meta.id, meta.tool], children)
        }
        def sources = unchanged.mix(ASSESS_CONSISTENCY.out.child_xy.map { meta, child -> tuple([meta.id, meta.tool], [child]) })
        def inputs = ASSESS_CONSISTENCY.out.annotated.map { meta, vcf, tbi -> tuple([meta.id, meta.tool], meta, vcf, tbi) }
            .join(sources, failOnDuplicate: true, failOnMismatch: true).map { key, meta, vcf, tbi, children -> tuple(meta, vcf, tbi, children) }
        STRATIFY_COUNT(inputs, index)
    }
    grouped = ASSESS_CONSISTENCY.out.metrics
        .map { meta, metrics ->
            def expected = meta.type == 'sm' ? tools : mergers
            tuple(groupKey(meta.id, expected.size()), meta, metrics)
        }
        .groupTuple()
        .map { key, metas, metrics ->
            def expected = metas[0].type == 'sm' ? tools : mergers
            if (metas.collect { it.tool }.sort() != expected.sort(false)) error "Invalid tool set for ${key}"
            def order = expected.sort(false).collect { tool -> metas.findIndexOf { it.tool == tool } }
            tuple(metas[0].findAll { k, v -> k != 'tool' }, order.collect { metrics[it] })
        }
    SUMMARY(grouped)

    emit:
    versions  = ASSESS_CONSISTENCY.out.versions.mix(SUMMARY.out.versions)
    annotated = ASSESS_CONSISTENCY.out.annotated
    metrics   = ASSESS_CONSISTENCY.out.metrics
    tables    = ASSESS_CONSISTENCY.out.table
    summary   = SUMMARY.out.table
}
