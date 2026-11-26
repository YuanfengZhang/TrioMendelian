include { ANNOTATE } from '../../../modules/local/annotate'
include { SUMMARY  } from '../../../modules/local/summary'

workflow EVALUATE_TRIO {
    take:
    results
    original
    parBeds
    tools
    mergers

    main:
    // Each analysis has one original and multiple tool results: keyed one-to-many.
    contexts = results.map { meta, vcf -> tuple(meta.id, meta, vcf) }
        .combine(original.map { meta, vcf -> tuple(meta.id, vcf) }, by: 0)
        .map { id, meta, vcf, originalVcf -> tuple(meta, vcf, originalVcf) }
    ANNOTATE(contexts, parBeds)
    grouped = ANNOTATE.out.metrics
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
    versions  = ANNOTATE.out.versions.mix(SUMMARY.out.versions)
    annotated = ANNOTATE.out.annotated
    metrics   = ANNOTATE.out.metrics
    tables    = ANNOTATE.out.table
    summary   = SUMMARY.out.table
    report    = SUMMARY.out.report
}
