include { SV_PREPARE     } from '../../../modules/local/sv_prepare'
include { PHAB           } from '../../../modules/local/truvari/phab'
include { SPLIT_SV       } from '../../../modules/local/split_sv'
include { SURVIVOR_MERGE } from '../../../modules/local/survivor/merge'
include { JASMINE_MERGE  } from '../../../modules/local/jasmine/merge'

workflow SV_HARMONIZE_MERGE {
    take:
    trios
    reference
    mergers
    targetBeds

    main:
    SV_PREPARE(trios, reference)
    PHAB(SV_PREPARE.out.supported, reference)
    SPLIT_SV(PHAB.out.vcf, targetBeds)
    versions = SV_PREPARE.out.versions.mix(PHAB.out.versions, SPLIT_SV.out.versions)
    results = Channel.empty()
    if ('survivor' in mergers) {
        SURVIVOR_MERGE(SPLIT_SV.out.vcfs)
        results = results.mix(SURVIVOR_MERGE.out.result)
        versions = versions.mix(SURVIVOR_MERGE.out.versions)
    }
    if ('jasmine' in mergers) {
        JASMINE_MERGE(SPLIT_SV.out.jasmine)
        results = results.mix(JASMINE_MERGE.out.result)
        versions = versions.mix(JASMINE_MERGE.out.versions)
    }

    evidence = SPLIT_SV.out.evidence.map { meta, split -> tuple(meta.id, meta, split) }
        .join(trios.map { meta, vcfs, indices -> tuple(meta.id, vcfs, indices) })
        .map { id, meta, split, vcfs, indices -> tuple(meta, [split] + vcfs + indices) }

    emit:
    scoring_evidence = evidence
    versions = versions
    results = results
    original = PHAB.out.vcf
    unsupported = SV_PREPARE.out.unsupported
    unsupported_metrics = SV_PREPARE.out.metrics
    split_metrics = SPLIT_SV.out.metrics
}
