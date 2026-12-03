#!/usr/bin/env nextflow

include { TRIOMENDELIAN } from './workflows/triomendelian'

workflow {
    if (params.help) {
        log.info 'TrioMendelian [--input samples.csv | --mother VCF --father VCF --child VCF --type sm|sv] --fasta FASTA [--sm-tools vbt,bcftools,rtgtools] [--sv-merge survivor,jasmine] [--gender female|male|unknown] [--par-dir DIR] [--ypar-masked true|false] [--miss-as-ref true|false] [--regions-bed BED] [--stratification FILE] [--phab-align mafft|poa|wfa] [--phab-args OPTIONS] (tool-specific extra arguments also accept process selector ext.args)'
        log.info 'Tool options: --samtools-faidx-args, --bcftools-view-args (alias --prepare-view-args), --prepare-norm-args, --prepare-sort-args, --bcftools-reheader-args, --bcftools-merge-args, --split-norm-args, --annotate-sort-args, --rtg-format-args, --rtg-mendelian-args, --vbt-args, --jasmine-args, --phab-args, --bcftools-mendelian-args, --bcftools-mendelian-plugin-args. Quote each option string. Managed inputs, outputs, sample order, GT rules, threads and PHAB backend cannot be overridden.'
    } else {
        def aliases = [
            'regions-bed': 'regions_bed',
            'bcftools-view-args': 'bcftools_view_args',
            'sm-tools'                      : 'sm_tools',
            'sv-merge'                      : 'sv_merge',
            'child-sex'                     : 'child_sex',
            'par-dir'                       : 'par_dir',
            'miss-as-ref'                   : 'miss_as_ref',
            'ypar-masked'                   : 'ypar_masked',
            'max-cpus'                      : 'max_cpus',
            'max-memory'                    : 'max_memory',
            'sv-min-size'                   : 'sv_min_size',
            'sv-max-size'                   : 'sv_max_size',
            'sv-distance'                   : 'sv_distance',
            'phab-align'                    : 'phab_align',
            'samtools-faidx-args'           : 'samtools_faidx_args',
            'prepare-view-args'             : 'prepare_view_args',
            'prepare-norm-args'             : 'prepare_norm_args',
            'prepare-sort-args'             : 'prepare_sort_args',
            'bcftools-reheader-args'        : 'bcftools_reheader_args',
            'bcftools-merge-args'           : 'bcftools_merge_args',
            'split-norm-args'               : 'split_norm_args',
            'annotate-sort-args'            : 'annotate_sort_args',
            'rtg-format-args'               : 'rtg_format_args',
            'rtg-mendelian-args'            : 'rtg_mendelian_args',
            'vbt-args'                      : 'vbt_args',
            'jasmine-args'                  : 'jasmine_args',
            'phab-args'                     : 'phab_args',
            'bcftools-mendelian-args'       : 'bcftools_mendelian_args',
            'bcftools-mendelian-plugin-args': 'bcftools_mendelian_plugin_args'
        ]
        // Nextflow normalizes parameter names; conflict checks must read the CLI before normalization.
        def rawCommand = workflow.commandLine ?: System.getenv('NXF_CLI')
        def cliTokens = TrioInputs.commandTokens(rawCommand)
        def publicOptions = cliTokens.findAll { it.startsWith('--') }.collect { it.substring(2).split('=', 2)[0] }
        if (publicOptions.any { it.contains('_') }) error 'Public options must use kebab-case'
        publicOptions.countBy { it }.each { name, count ->
            if (count > 1) error "Duplicate option --${name}"
        }
        def effective = [
            sm_tools:   params.sm_tools,
            sv_merge:   params.sv_merge,
            child_sex:  params.child_sex,
            par_dir:    params.par_dir,
            miss_as_ref: params.miss_as_ref,
            ypar_masked: params.ypar_masked,
            phab_align: params.phab_align
        ]
        aliases.each { hyphen, underscore ->
            def hasHyphen = cliTokens.any { it == "--${hyphen}" || it.startsWith("--${hyphen}=") }
            def camel = underscore.replaceAll(/_([a-z])/) { all, letter -> letter.toUpperCase() }
            if (hasHyphen || params.containsKey(camel)) {
                def value = params.containsKey(camel) ? params[camel] : params[underscore]
                if (value == null) error "Missing value for --${hyphen}"
                effective[underscore] = value
                params[underscore] = value
            }
        }
        if (params.containsKey('regions') || params.containsKey('region')) error 'Use --regions-bed FILE or --bcftools-view-args for inline targets instead of --regions/--region'
        if (params.bcftools_view_args && params.prepare_view_args && params.bcftools_view_args != params.prepare_view_args) error 'Conflicting --bcftools-view-args and --prepare-view-args'
        def targetBeds = []
        if (params.regions_bed != null) {
            def bed = TrioInputs.inputFile(params.regions_bed, launchDir, '--regions-bed')
            if (!(bed.name.endsWith('.bed') || bed.name.endsWith('.bed.gz'))) error '--regions-bed requires .bed or .bed.gz'
            targetBeds = [bed]
        }
        if (!(effective.phab_align in ['mafft','poa','wfa'])) error '--phab-align must be mafft, poa or wfa'
        (params.input ? ['fasta'] : ['mother','father','child','fasta']).each { k ->
            if (!params[k]) error "Missing --${k}"
        }
        if (!params.input && !(params.type in ['sm','sv'])) error '--type must be sm or sv'
        if (params.gender != null) {
            if (cliTokens.any {
                it == '--child-sex' || it.startsWith('--child-sex=')
            } && effective.child_sex != params.gender) {
                error 'Conflicting --gender and --child-sex'
            }
            effective.child_sex = params.gender
        }
        if (!(effective.ypar_masked instanceof Boolean) && !(effective.ypar_masked?.toString() in ['true', 'false'])) {
            error '--ypar-masked must be true or false'
        }
        effective.ypar_masked = effective.ypar_masked.toString() == 'true'
        if (!(effective.miss_as_ref.toString() in ['true', 'false'])) error '--miss-as-ref must be true or false'
        effective.miss_as_ref = effective.miss_as_ref.toString() == 'true'
        def parBeds = []
        if (effective.par_dir) {
            def directory = file(effective.par_dir)
            if (directory.isDirectory()) {
                ['X', 'Y'].each { chrom ->
                    ['PAR', 'nonPAR'].each { region ->
                        def matches = directory.listFiles().findAll {
                            it.name.endsWith("chr${chrom}_${region}.bed") ||
                                it.name.endsWith("chr${chrom}_${region}.bed.gz")
                        }
                        if (matches.size() > 1) error "Ambiguous XY BED for ${chrom} ${region}"
                        parBeds.addAll(matches)
                    }
                }
            }
            if (parBeds.size() != 4) {
                error '--par-dir requires exactly four X/Y PAR and nonPAR BEDs'
            }
        }
        if (effective.par_dir) {
            def manifest = file(effective.par_dir).resolve('par_regions.tsv')
            if (manifest.exists()) parBeds.add(manifest)
        }
        if (effective.ypar_masked && !effective.par_dir) error '--ypar-masked requires --par-dir'
        if (!(effective.child_sex in ['female','male','unknown'])) error 'Invalid --child-sex'
        def tools = effective.sm_tools.tokenize(',').collect { it.trim() }.unique()
        def mergers = effective.sv_merge.tokenize(',').collect { it.trim().toLowerCase() }.unique()
        if (!tools || tools.any { !(it in ['vbt','bcftools','rtgtools']) }) error 'Invalid --sm-tools'
        if (!mergers || mergers.any { !(it in ['survivor','jasmine']) }) error 'Invalid --sv-merge'
        ['motherSample', 'fatherSample', 'childSample', 'mother-sample', 'father-sample', 'child-sample'].each { key ->
            if (params.containsKey(key) && params[key] != null) error "Sample selectors are no longer supported; --mother, --father and --child must each contain one VCF sample"
        }
        def strata = null
        if (params.stratification != null) {
            def manifest = TrioInputs.inputFile(params.stratification, launchDir, '--stratification')
            if (manifest.name.endsWith('.parquet')) {
                strata = [index: manifest]
            } else if (manifest.name.endsWith('.tsv')) {
                def labels = [] as Set
                def beds = manifest.readLines('UTF-8').withIndex().collect { line, i ->
                    def fields = line.split('\t', -1)
                    if (fields.size() != 2 || !fields[0].trim() || !labels.add(fields[0])) error "Invalid or duplicate stratification label at row ${i + 1}"
                    TrioInputs.inputFile(fields[1], manifest.parent, "Stratification row ${i + 1}")
                }
                if (!beds) error 'Empty stratification manifest'
                strata = [manifest: manifest, beds: beds]
            } else error 'Expected a .tsv manifest or project .parquet index'
        }
        def analyses
        def csvGate = Channel.value(true)
        if (params.input) {
            ['mother', 'father', 'child'].each { key ->
                if (params[key] != null) error "--input cannot be combined with --${key}"
            }
            def rowOverrides = ['type', 'child_sex', 'child-sex', 'childSex', 'gender']
            if (cliTokens.any { token -> rowOverrides.any { token == "--${it}" || token.startsWith("--${it}=") } }) {
                error '--input cannot be combined with explicit --type, --child-sex or --gender'
            }
            cliTokens.eachWithIndex { token, index ->
                if (token == '-params-file' || token.startsWith('-params-file=')) {
                    def name = token.contains('=') ? token.substring(token.indexOf('=') + 1) : cliTokens[index + 1]
                    def supplied = new org.yaml.snakeyaml.Yaml().load(file(name).text)
                    if (supplied instanceof Map && supplied.keySet().any { it in rowOverrides }) {
                        error '--input cannot be combined with type/sex/gender keys in a params file'
                    }
                }
            }
            def sheet = file(params.input, checkIfExists: true)
            def raw = sheet.text
            def records = TrioInputs.records(raw)
            analyses = records.drop(1).withIndex().collect { values, index ->
                def row = [records[0], values].transpose().collectEntries { key, value -> [(key): value] }
                TrioInputs.analysis(row, sheet.toAbsolutePath().parent, index + 2)
            }
            def sharedInputs = [params.fasta, params.input] + targetBeds + (strata?.index ? [strata.index] : strata ? [strata.manifest] + strata.beds : []) + parBeds.collect { it.toString() }
            TrioInputs.destinations(analyses, file(params.outdir), projectDir, file(workflow.workDir), sharedInputs)
            // Nextflow's line-based CSV dialect cannot read RFC doubled quotes or embedded newlines.
            // Transport validated cells as Base64, then decode before the whole-sheet channel barrier.
            def transported = records[0].join(',') + '\n' + records.drop(1).collect { values ->
                values.collect { it.getBytes('UTF-8').encodeBase64().toString() }.join(',')
            }.join('\n')
            csvGate = Channel.value(transported).splitCsv(header: true).map { encoded ->
                encoded.collectEntries { key, value -> [(key): new String(value.decodeBase64(), 'UTF-8')] }
            }.toList().map { rows ->
                if (rows.size() != records.size() - 1) error 'CSV parser row count mismatch'
                rows.eachWithIndex { row, i ->
                    if (row != [records[0], records[i + 1]].transpose().collectEntries { k, v -> [(k): v] }) {
                        error "CSV row ${i + 2}: parser dialect mismatch"
                    }
                }
                true
            }

        } else {
            def values = [mother: params.mother, father: params.father, child: params.child,
                          child_gender: effective.child_sex, type: params.type, outdir: params.outdir]
            def row = TrioInputs.analysis(values, launchDir, 1)
            analyses = [row]
        }
        analyses = analyses.collect { it + [miss_as_ref: effective.miss_as_ref, ypar_masked: effective.ypar_masked, xy_policy_version: 'xy-native-v1'] }
        // Resolve all common resources before releasing any analysis tasks.
        def fasta = TrioInputs.inputFile(params.fasta, launchDir, '--fasta')
        def javaSelected = analyses.any { row -> (row.type == 'sm' && tools.contains('rtgtools')) ||
            (row.type == 'sv' && mergers.contains('jasmine')) }
        if (javaSelected && nextflow.util.MemoryUnit.of(params.max_memory.toString()) < 2.GB) {
            error '--max-memory must be at least 2 GB for RTG or Jasmine (1 GB minimum heap plus 1 GB non-heap headroom)'
        }
        TRIOMENDELIAN(analyses, fasta, tools, mergers, parBeds, csvGate, strata, targetBeds)
    }
}
