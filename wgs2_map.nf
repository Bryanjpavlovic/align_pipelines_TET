#!/usr/bin/env nextflow
nextflow.enable.dsl=2

include {
    split_reads as WGS2_SPLIT;
    mm2_idx as WGS2_INDEX;
    align_dna_files as WGS2_ALIGN;
    cat_dna_bams as WGS2_MERGE;
    dna_mkdup as WGS2_MARKDUP
} from './workflows/align_dna.nf'

include {
    WGS2_PANEL; WGS2_MAPS; WGS2_QC_ASSETS;
    WGS2_CALL_EXAMPLES; WGS2_CALL_INFERENCE; WGS2_CALL_POSTPROCESS; WGS2_CALL_GATHER; WGS2_MITOCHONDRIA;
    WGS2_PHASE; WGS2_PHASE_GATHER; WGS2_HAPLOTAG;
    WGS2_SAMPLE_QC; WGS2_SUMMARY
} from './workflows/wgs2_analysis.nf'

def shell_quote(value) {
    return "'" + value.toString().replace("'", "'\"'\"'") + "'"
}

def as_list(value) {
    return value instanceof Collection ? value : [value]
}

def chunk_number(path) {
    def match = path.name =~ /\.(\d+)\.fastq\.gz$/
    if (!match.find()) error("Unexpected split FASTQ filename: ${path}")
    return match.group(1) as int
}

process WGS2_REFERENCE {
    publishDir "${params.output_directory}/reference", mode: 'copy'

    input:
    tuple val(reference_url), path(local_reference, stageAs: 'input/*')

    output:
    tuple path('reference.fa'), path('reference.fa.fai')

    script:
    def source = local_reference ? local_reference.toString() : 'download.fa.gz'
    def download = local_reference ? '' : "curl --fail --location --retry 3 --output download.fa.gz ${shell_quote(reference_url)}"
    """
    set -eo pipefail
    ${download}
    if file -L --mime-type -b ${shell_quote(source)} | grep -q 'gzip'; then
        gzip -dc ${shell_quote(source)} > reference.fa
    else
        cp ${shell_quote(source)} reference.fa
    fi
    samtools faidx reference.fa
    """
}

process WGS2_QC {
    tag { sample }
    publishDir "${params.output_directory}/qc", mode: 'copy'

    input:
    tuple val(sample), path(bam), path(bai), path(markdup_stats)

    output:
    tuple path("${sample}.stats.txt"), path("${sample}.coverage.tsv")

    script:
    def hts_threads = Math.max(0, (task.cpus as int) - 1)
    """
    set -eo pipefail
    samtools stats -@ ${hts_threads} ${shell_quote(bam)} > ${shell_quote(sample + '.stats.txt')}
    samtools coverage --ff 3844 -q ${params.qc_mapq} -Q ${params.qc_baseq} \
        -o ${shell_quote(sample + '.coverage.tsv')} ${shell_quote(bam)}
    """
}

workflow {
    if (!params.sample_id || !params.output_directory)
        error('sample_id and output_directory are required')
    if (!(params.sample_id ==~ /[A-Za-z0-9_.-]+/))
        error('sample_id may contain letters, digits, underscore, dot and hyphen')
    if (!params.input_bam && (params.threads as int) < 5)
        error('Mapping requires threads >= 5 to budget the mapper and concurrent SAM pipeline')
    if ((params.num_chunks as int) < 1)
        error('num_chunks must be positive')
    if (!params.lanes || !params.splitter)
        error('lanes and the installed split_read_files path are required')
    if (!params.dna_ref && !params.reference_url)
        error('Provide dna_ref or reference_url for this mapping run')
    if (params.lanes.collect { it.rg_lb }.unique().size() != 1)
        error('This entry point expects one physical library across all selected lanes')
    if (params.lanes.collect { it.rg_id }.unique().size() != params.lanes.size())
        error('Each input lane must have a distinct rg_id')

    def reference_input = params.dna_ref
        ? Channel.of(tuple('', file(params.dna_ref, checkIfExists: true)))
        : Channel.of(tuple(params.reference_url, []))
    def reference = WGS2_REFERENCE(reference_input)
    def marked
    if (params.input_bam) {
        marked = Channel.of(tuple(params.sample_id,
            file(params.input_bam, checkIfExists: true),
            file(params.input_bai, checkIfExists: true), []))
    } else {
    def lane_metadata = [:]
    def inputs = params.lanes.collect { lane ->
        ['id', 'r1', 'r2', 'rg_id', 'rg_pu', 'rg_lb'].each { key ->
            if (!lane[key]) error("Lane is missing required field ${key}: ${lane}")
        }
        ['rg_id', 'rg_pu', 'rg_lb'].each { key ->
            if (lane[key].toString() =~ /[\t\r\n\\]/)
                error("Invalid control character or backslash in ${key} for ${lane.id}")
        }
        def r1 = file(lane.r1, checkIfExists: true)
        def r2 = file(lane.r2, checkIfExists: true)
        if (!r1.name.endsWith('_R1_001.fastq.gz') || !r2.name.endsWith('_R2_001.fastq.gz'))
            error("Expected Illumina R1/R2 FASTQ names for ${lane.id}")
        def basename = r1.name.replaceFirst(/_R1_001\.fastq\.gz$/, '')
        if (r2.name.replaceFirst(/_R2_001\.fastq\.gz$/, '') != basename)
            error("R1/R2 basenames do not match for ${lane.id}")
        if (lane_metadata.containsKey(basename))
            error("Repeated FASTQ basename needs a distinct source name: ${basename}")
        lane_metadata[basename] = "@RG\\tID:${lane.rg_id}\\tSM:${params.sample_id}\\tLB:${lane.rg_lb}\\tPL:ILLUMINA\\tPU:${lane.rg_pu}"
        tuple(params.sample_id, basename, r1, r2)
    }

    log.info "WGS mapping without UMIs: ${params.sample_id}; ${inputs.size()} lanes; one library"
    log.info "Mapping allocation: ${params.threads} CPUs, ${params.memgb} GB; ${params.num_chunks} chunks/lane; maxForks=${params.max_forks}"
    log.info "Output: ${params.output_directory}"
    log.info 'Duplicate policy: coordinates across all selected lanes; duplicates retained and flagged'

    def indexed_reference = WGS2_INDEX(reference.map { fa, fai -> fa })
    def split_pairs = WGS2_SPLIT(Channel.fromList(inputs)).flatMap { sample, basename, r1_files, r2_files ->
        def first = as_list(r1_files).collectEntries { path -> [(chunk_number(path)): path] }
        def second = as_list(r2_files).collectEntries { path -> [(chunk_number(path)): path] }
        if (first.keySet() != second.keySet() || first.size() != (params.num_chunks as int))
            error("Incomplete or unmatched split FASTQs for ${basename}")
        first.keySet().sort().collect { number ->
            tuple(sample, basename, lane_metadata[basename], number, first[number], second[number])
        }
    }
    def aligned = WGS2_ALIGN(split_pairs.combine(indexed_reference))
    def library_bams = aligned.groupTuple().map { sample, bams, bais ->
        def ordered = as_list(bams).sort { it.name }
        def indexes = as_list(bais).collectEntries { path -> [(path.name): path] }
        def ordered_indexes = ordered.collect { bam ->
            def index = indexes[bam.name + '.bai']
            if (!index) error("Missing chunk BAM index for ${bam}")
            index
        }
        tuple(sample, ordered, ordered_indexes)
    }
    def merged = WGS2_MERGE(library_bams)
    marked = WGS2_MARKDUP(merged)
    }
    WGS2_QC(marked)

    if (params.analysis_enabled) {
        def resource_helper = file("${projectDir}/scripts/wgs_phasing/prepare_phase_resources.py", checkIfExists: true)
        def call_helper = file("${projectDir}/scripts/wgs_phasing/call_variants.py", checkIfExists: true)
        def phase_helper = file("${projectDir}/scripts/wgs_phasing/phase_variants.py", checkIfExists: true)
        def qc_helper = file("${projectDir}/scripts/wgs_phasing/wgs2_sample_qc.py", checkIfExists: true)
        def supplied_panel = params.panel_bcf
            ? Channel.of(tuple(file(params.panel_bcf, checkIfExists: true), file(params.panel_bcf + '.csi', checkIfExists: true)))
            : Channel.of(tuple([], []))
        def panel = WGS2_PANEL(resource_helper, supplied_panel)
        def maps = WGS2_MAPS(resource_helper)
        def qc_assets = WGS2_QC_ASSETS(panel.combine(reference), resource_helper)
        def bam_reference = marked.map { sample, bam, bai, stats -> tuple(sample, bam, bai) }.combine(reference)
        def chromosomes = (1..22).collect { 'chr' + it } + ['chrX', 'chrY']
        def ordering = chromosomes.withIndex().collectEntries { chrom, rank -> [(chrom): rank] }
        def call_inputs = Channel.fromList(chromosomes).combine(bam_reference).combine(maps.map { directory, par -> par })
        def examples = WGS2_CALL_EXAMPLES(call_inputs, call_helper)
        def inference = WGS2_CALL_INFERENCE(examples, call_helper)
        def called = WGS2_CALL_POSTPROCESS(inference, call_helper)
        def ordered_calls = called.calls.collect(flat: false).map { rows ->
            def sorted = rows.sort { ordering[it[0]] }
            tuple(params.sample_id, sorted.collect { it[1] }, sorted.collect { it[2] },
                sorted.collect { it[3] }, sorted.collect { it[4] })
        }
        def master = WGS2_CALL_GATHER(ordered_calls.combine(reference), call_helper)
        def mitochondria = WGS2_MITOCHONDRIA(bam_reference, call_helper)
        def phase_inputs = called.calls.filter { chrom, vcf, index, gvcf, gi -> chrom != 'chrY' }
            .map { chrom, vcf, index, gvcf, gi -> tuple(chrom, params.sample_id, vcf, index, gvcf, gi) }
            .combine(bam_reference.map { sample, bam, bai, fa, fai -> tuple(bam, bai, fa, fai) })
            .combine(panel).combine(maps)
        def phased = WGS2_PHASE(phase_inputs, phase_helper)
        def phase_files = phased.calls.collect(flat: false).map { rows ->
            def sorted = rows.sort { ordering[it[0]] }
            tuple(sorted.collect { it[1] }, sorted.collect { it[2] }, sorted.collect { it[3] },
                sorted.collect { it[4] }, sorted.collect { it[5] }, sorted.collect { it[6] }, sorted.collect { it[7] })
        }
        def full_phase = WGS2_PHASE_GATHER(master.master.combine(phase_files), phase_helper)
        def haplotags = WGS2_HAPLOTAG(full_phase.reads.combine(bam_reference), phase_helper)
        def qc = WGS2_SAMPLE_QC(bam_reference.combine(qc_assets), qc_helper)
        WGS2_SUMMARY(qc.metrics.combine(master.metrics).combine(mitochondria.metrics).combine(full_phase.metrics).combine(haplotags.map { files -> tuple(files) }), qc_helper)
    }
}
