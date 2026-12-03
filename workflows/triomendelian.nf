include { STRATIFY_PREPARE } from '../modules/local/stratify_prepare'
include { RUN_INFO           } from '../modules/local/run_info'
include { BATCH_PRECHECK    } from '../modules/local/batch_precheck'
include { PREPARE_TRIO       } from '../subworkflows/local/prepare_trio'
include { SM_MENDELIAN       } from '../subworkflows/local/sm_mendelian'
include { SV_HARMONIZE_MERGE } from '../subworkflows/local/sv_harmonize_merge'
include { EVALUATE_TRIO      } from '../subworkflows/local/evaluate_trio'

workflow TRIOMENDELIAN {
    take:
    analyses
    fasta
    tools
    mergers
    parBeds
    csvGate
    strata
    targetBeds

    main:
    def gate = csvGate
    def index = Channel.empty()
    if (strata?.index) {
        index = Channel.value(strata.index)
    } else if (strata) {
        STRATIFY_PREPARE(strata.manifest, strata.beds, file("${projectDir}/bin/stratify_prepare.py"), file("${projectDir}/bin/parallel_prepare.py"))
        index = STRATIFY_PREPARE.out.index.first()
        gate = csvGate.combine(index).map { ignored, prepared -> true }.first()
    }
    // Keep the first row/role for diagnostics; shared VCF headers need only one check.
    def checks = analyses.collectMany { row ->
        ['mother', 'father', 'child'].collect { role -> [source: row[role], row: row.csv_row, role: role] }
    }.unique { it.source }
    BATCH_PRECHECK(checks, checks.collect { file(it.source) }, gate)
    rows = Channel.fromList(analyses).combine(BATCH_PRECHECK.out.ready.first()).map { meta, ready -> meta }
    samples = rows.flatMap { meta ->
        ['mother', 'father', 'child'].collect { role -> tuple(meta + [role: role], file(meta[role]), '') }
    }
    gatedReference = BATCH_PRECHECK.out.ready.map { ready -> fasta }.first()
    PREPARE_TRIO(samples, gatedReference, targetBeds)
    modes = PREPARE_TRIO.out.trios.branch { meta, vcfs, indices ->
        sm: meta.type == 'sm'
        sv: meta.type == 'sv'
    }
    results = Channel.empty()
    originals = Channel.empty()
    branchVersions = Channel.empty()
    sharedSmVersions = Channel.empty()
    if (analyses.any { it.type == 'sm' }) {
        SM_MENDELIAN(modes.sm, PREPARE_TRIO.out.reference, tools, Channel.value(parBeds))
        results = results.mix(SM_MENDELIAN.out.results)
        smOriginal = SM_MENDELIAN.out.original
        originals = originals.mix(smOriginal.filter { meta, vcf -> !meta.miss_as_ref })
        smProof = smOriginal.filter { meta, vcf -> meta.miss_as_ref }
            .map { meta, vcf -> tuple(meta.id, meta, vcf) }
            .join(PREPARE_TRIO.out.sm_inputs)
            .map { id, meta, merged, inputs -> tuple(meta, [merged] + inputs) }
        originals = originals.mix(smProof)
        branchVersions = branchVersions.mix(SM_MENDELIAN.out.versions)
        sharedSmVersions = SM_MENDELIAN.out.shared_versions
    }
    if (analyses.any { it.type == 'sv' }) {
        SV_HARMONIZE_MERGE(modes.sv, PREPARE_TRIO.out.reference, mergers, targetBeds)
        results = results.mix(SV_HARMONIZE_MERGE.out.results)
        evidence = SV_HARMONIZE_MERGE.out.scoring_evidence
        if (analyses.any { it.miss_as_ref }) {
            evidence = evidence.map { meta, files -> tuple(meta.id, meta, files) }
                .join(PREPARE_TRIO.out.raw).map { id, meta, files, raw -> tuple(meta, files + raw.flatten()) }
        }
        originals = originals.mix(evidence)
        branchVersions = branchVersions.mix(SV_HARMONIZE_MERGE.out.versions)
    }
    EVALUATE_TRIO(results, originals, Channel.value(parBeds), tools, mergers, index)
    shared = PREPARE_TRIO.out.reference_versions.toList().map { [files: it] }
    sdf = sharedSmVersions.toList().map { [files: it] }
    versions = PREPARE_TRIO.out.versions.mix(branchVersions, EVALUATE_TRIO.out.versions)
        .map { meta, version -> tuple(meta.id, meta, version) }
        .groupTuple()
        .combine(shared)
        .combine(sdf)
        .map { id, metas, files, refFiles, sdfFiles ->
            def meta = metas[0].findAll { k, v -> !(k in ['role', 'tool']) }
            tuple(meta, files + refFiles.files + (meta.type == 'sm' ? sdfFiles.files : []))
        }
    RUN_INFO(versions, tools, mergers, parBeds)

    emit:
    annotated = EVALUATE_TRIO.out.annotated
    metrics   = EVALUATE_TRIO.out.metrics
    summary   = EVALUATE_TRIO.out.summary
}
