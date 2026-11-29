include { MERGE_SM   } from '../../../modules/local/merge_sm'
include { MAKE_PED   } from '../../../modules/local/make_ped'
include { BCF_MENDEL } from '../../../modules/local/bcftools/mendelian2'
include { VBT_MENDEL } from '../../../modules/local/vbt/mendelian'
include { RTG_FORMAT } from '../../../modules/local/rtg/format'
include { RTG_MENDEL } from '../../../modules/local/rtg/mendelian'

workflow SM_MENDELIAN {
    take:
    trios
    reference
    tools
    parBeds

    main:
    MERGE_SM(trios)
    MAKE_PED(trios.map { meta, vcfs, indices -> meta })
    joined = MERGE_SM.out.vcf.map { meta, vcf -> tuple(meta.id, meta, vcf) }
        .join(MERGE_SM.out.index.map { meta, index -> tuple(meta.id, index) }, failOnDuplicate: true, failOnMismatch: true)
        .join(MAKE_PED.out.pedigree.map { meta, ped -> tuple(meta.id, ped) }, failOnDuplicate: true, failOnMismatch: true)
        .map { id, meta, vcf, index, ped -> tuple(meta, vcf, index, ped) }
    versions = MERGE_SM.out.versions.mix(MAKE_PED.out.versions)
    sharedVersions = Channel.empty()
    results = Channel.empty()
    if ('bcftools' in tools) {
        BCF_MENDEL(joined, parBeds)
        results = results.mix(BCF_MENDEL.out.result)
        versions = versions.mix(BCF_MENDEL.out.versions)
    }
    if ('vbt' in tools) {
        VBT_MENDEL(trios, reference, parBeds)
        results = results.mix(VBT_MENDEL.out.result)
        versions = versions.mix(VBT_MENDEL.out.versions)
    }
    if ('rtgtools' in tools) {
        RTG_FORMAT(reference)
        RTG_MENDEL(joined, RTG_FORMAT.out.sdf.first(), parBeds)
        results = results.mix(RTG_MENDEL.out.result)
        versions = versions.mix(RTG_MENDEL.out.versions)
        sharedVersions = RTG_FORMAT.out.versions
    }

    emit:
    versions = versions
    shared_versions = sharedVersions
    results = results
    original = MERGE_SM.out.vcf
}
