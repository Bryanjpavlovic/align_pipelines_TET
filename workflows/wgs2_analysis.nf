// Downstream analysis of the existing WGS2 mapping outputs.
// All Python helpers are task inputs so Nextflow caches the code actually run.
nextflow.enable.dsl=2

def sq(value) { "'" + value.toString().replace("'", "'\"'\"'") + "'" }
def quoted_paths(values) { values.collect { sq(it) }.join(' ') }

process WGS2_PANEL {
    publishDir "${params.output_directory}/resources", mode: 'copy'
    input:
    path helper
    tuple path(local_panel, stageAs: 'input/*'), path(local_index, stageAs: 'input/*')
    output:
    tuple path('resources/panel.bcf'), path('resources/panel.bcf.csi')
    script:
    def command = local_panel
        ? "mkdir -p resources; cp ${sq(local_panel)} resources/panel.bcf; cp ${sq(local_index)} resources/panel.bcf.csi"
        : "python3 ${sq(helper)} panel --output-dir resources"
    """
    ${command}
    """
}

process WGS2_MAPS {
    publishDir "${params.output_directory}/resources", mode: 'copy'
    input:
    path helper
    output:
    tuple path('resources/maps'), path('resources/chm13.par.bed')
    script:
    """
    python3 ${sq(helper)} maps --output-dir resources
    """
}

process WGS2_QC_ASSETS {
    publishDir "${params.output_directory}/resources", mode: 'copy'
    input:
    tuple path(panel), path(panel_index), path(reference), path(fai)
    path helper
    output:
    path('qc_assets')
    script:
    """
    python3 ${sq(helper)} qc-assets --panel ${sq(panel)} --reference ${sq(reference)} \
        --output-dir qc_assets --threads ${task.cpus}
    """
}

process WGS2_CALL_EXAMPLES {
    tag { "${sample}:${chrom}" }
    input:
    tuple val(chrom), val(sample), path(bam), path(bai), path(reference), path(fai), path(par)
    path helper
    output:
    tuple val(chrom), val(sample), path(bam), path(bai), path(reference), path(fai), path(par),
        path("${sample}.${chrom}.examples")
    script:
    """
    python3 ${sq(helper)} nuclear --stage examples --chrom ${sq(chrom)} --reference ${sq(reference)} \
        --bam ${sq(bam)} --sample ${sq(sample)} --par-bed ${sq(par)} \
        --deepvariant-root ${sq(params.deepvariant_root)} \
        --threads ${task.cpus} --output-prefix ${sq(sample + '.' + chrom)}
    """
}

process WGS2_CALL_INFERENCE {
    tag { "${sample}:${chrom}" }
    input:
    tuple val(chrom), val(sample), path(bam), path(bai), path(reference), path(fai), path(par), path(examples)
    path helper
    output:
    tuple val(chrom), val(sample), path(bam), path(bai), path(reference), path(fai), path(par), path(examples),
        path("${sample}.${chrom}.inference.tfrecord.gz")
    script:
    """
    python3 ${sq(helper)} nuclear --stage inference --chrom ${sq(chrom)} --reference ${sq(reference)} \
        --bam ${sq(bam)} --sample ${sq(sample)} --par-bed ${sq(par)} \
        --deepvariant-root ${sq(params.deepvariant_root)} --examples-dir ${sq(examples)} \
        --threads ${task.cpus} --output-prefix ${sq(sample + '.' + chrom)}
    """
}

process WGS2_CALL_POSTPROCESS {
    tag { "${sample}:${chrom}" }
    publishDir "${params.output_directory}/calls/chromosomes", mode: 'copy'
    input:
    tuple val(chrom), val(sample), path(bam), path(bai), path(reference), path(fai), path(par), path(examples), path(inference)
    path helper
    output:
    tuple val(chrom), path("${sample}.${chrom}.normalized.vcf.gz"), path("${sample}.${chrom}.normalized.vcf.gz.tbi"),
        path("${sample}.${chrom}.g.vcf.gz"), path("${sample}.${chrom}.g.vcf.gz.tbi"), emit: calls
    path("${sample}.${chrom}.raw.vcf.gz*"), emit: raw
    path("${sample}.${chrom}.calling.json"), emit: metrics
    script:
    """
    python3 ${sq(helper)} nuclear --stage postprocess --chrom ${sq(chrom)} --reference ${sq(reference)} \
        --bam ${sq(bam)} --sample ${sq(sample)} --par-bed ${sq(par)} \
        --deepvariant-root ${sq(params.deepvariant_root)} \
        --examples-dir ${sq(examples)} --inference-file ${sq(inference)} \
        --threads ${task.cpus} --output-prefix ${sq(sample + '.' + chrom)}
    """
}

process WGS2_CALL_GATHER {
    publishDir "${params.output_directory}/calls", mode: 'copy'
    input:
    tuple val(sample), path(vcfs), path(vcf_indexes), path(gvcfs), path(gvcf_indexes), path(reference), path(fai)
    path helper
    output:
    tuple path("${sample}.nuclear.normalized.vcf.gz"), path("${sample}.nuclear.normalized.vcf.gz.tbi"), emit: master
    tuple path("${sample}.nuclear.g.vcf.gz"), path("${sample}.nuclear.g.vcf.gz.tbi"), emit: gvcf
    path("${sample}.nuclear.calling.json"), emit: metrics
    script:
    """
    python3 ${sq(helper)} gather --reference ${sq(reference)} --sample ${sq(sample)} \
        --bcftools bcftools --threads ${task.cpus} --vcfs ${quoted_paths(vcfs)} \
        --gvcfs ${quoted_paths(gvcfs)} --output-prefix ${sq(sample + '.nuclear')}
    """
}

process WGS2_MITOCHONDRIA {
    tag { sample }
    publishDir "${params.output_directory}/calls/mitochondria", mode: 'copy'
    input:
    tuple val(sample), path(bam), path(bai), path(reference), path(fai)
    path helper
    output:
    path("${sample}.chrM.calling.json"), emit: metrics
    path("${sample}.chrM.*vcf.gz*"), emit: variants
    path("${sample}.chrM.pileup.bcf*"), emit: pileup
    path("${sample}.chrM.read_counts.tsv"), emit: counts
    script:
    """
    python3 ${sq(helper)} mitochondria --reference ${sq(reference)} --bam ${sq(bam)} \
        --sample ${sq(sample)} --samtools samtools --bcftools bcftools \
        --threads ${task.cpus} --output-prefix ${sq(sample + '.chrM')}
    """
}

process WGS2_PHASE {
    tag { "${sample}:${chrom}" }
    publishDir "${params.output_directory}/phasing/chromosomes", mode: 'copy'
    input:
    tuple val(chrom), val(sample), path(vcf), path(vcf_index), path(gvcf), path(gvcf_index), path(bam), path(bai), path(reference), path(fai),
        path(panel), path(panel_index), path(maps), path(par)
    path helper
    output:
    tuple val(chrom), path("phase/${sample}.${chrom}.phased.vcf.gz"), path("phase/${sample}.${chrom}.phased.vcf.gz.csi"),
        path("phase/${sample}.${chrom}.population.vcf.gz"), path("phase/${sample}.${chrom}.population.vcf.gz.csi"),
        path("phase/${sample}.${chrom}.reads.vcf.gz"), path("phase/${sample}.${chrom}.reads.vcf.gz.csi"),
        path("phase/${sample}.${chrom}.phase_metrics.json"), emit: calls
    path('phase/*.log'), optional: true, emit: logs
    script:
    def x_maps = chrom == 'chrX' ? "--par1-map ${sq(maps.toString() + '/PAR1.gmap.gz')} --par2-map ${sq(maps.toString() + '/PAR2.gmap.gz')}" : ''
    """
    python3 ${sq(helper)} --vcf ${sq(vcf)} --gvcf ${sq(gvcf)} --bam ${sq(bam)} --reference ${sq(reference)} \
        --panel ${sq(panel)} --map ${sq(maps.toString() + '/' + chrom + '.gmap.gz')} \
        --par-bed ${sq(par)} ${x_maps} --contig ${sq(chrom)} --sample ${sq(sample)} \
        --sex male --threads ${task.cpus} --aux-min-gq ${params.aux_min_gq} \
        --aux-min-mac ${params.aux_min_mac} --outdir phase
    """
}

process WGS2_PHASE_GATHER {
    publishDir "${params.output_directory}/phasing", mode: 'copy'
    input:
    tuple path(master), path(master_index), path(phased), path(phased_indexes), path(population), path(population_indexes),
        path(reads), path(read_indexes), path(metrics)
    path helper
    output:
    tuple path("phase/${params.sample_id}.phased.vcf.gz"), path("phase/${params.sample_id}.phased.vcf.gz.csi"), emit: phased
    tuple path("phase/${params.sample_id}.population.vcf.gz"), path("phase/${params.sample_id}.population.vcf.gz.csi"), emit: population
    tuple path("phase/${params.sample_id}.reads.vcf.gz"), path("phase/${params.sample_id}.reads.vcf.gz.csi"), emit: reads
    path("phase/${params.sample_id}.phase_summary.json"), emit: metrics
    script:
    """
    python3 ${sq(helper)} gather --master ${sq(master)} --sample ${sq(params.sample_id)} --outdir phase \
        --phased ${quoted_paths(phased)} --population ${quoted_paths(population)} \
        --reads ${quoted_paths(reads)} --metrics ${quoted_paths(metrics)}
    """
}

process WGS2_HAPLOTAG {
    publishDir "${params.output_directory}/phasing", mode: 'copy'
    input:
    tuple path(vcf), path(vcf_index), val(sample), path(bam), path(bai), path(reference), path(fai)
    path helper
    output:
    path('haplotag/*')
    script:
    """
    python3 ${sq(helper)} haplotag --vcf ${sq(vcf)} --bam ${sq(bam)} --reference ${sq(reference)} \
        --sample ${sq(sample)} --threads ${task.cpus} --outdir haplotag
    """
}

process WGS2_SAMPLE_QC {
    publishDir "${params.output_directory}/qc/sample", mode: 'copy'
    input:
    tuple val(sample), path(bam), path(bai), path(reference), path(fai), path(assets)
    path helper
    output:
    path("qc/${sample}.qc.json"), emit: metrics
    path('qc/*'), emit: reports
    script:
    def lanes = params.lanes.collect { "--lane-rg ${sq(it.id + '=' + it.rg_id)}" }.join(' ')
    """
    mkdir -p qc
    python3 ${sq(helper)} run --bam ${sq(bam)} --reference ${sq(reference)} \
        --somalier-sites ${sq(assets.toString() + '/sites.vcf.gz')} \
        --somalier-reference-dir ${sq(assets.toString() + '/somalier')} \
        --ancestry-labels ${sq(assets.toString() + '/labels.tsv')} \
        --verifybamid-svd-prefix ${sq(assets.toString() + '/verifybamid2/panel')} \
        --output-prefix ${sq('qc/' + sample)} --threads ${task.cpus} ${lanes}
    """
}

process WGS2_SUMMARY {
    publishDir "${params.output_directory}", mode: 'copy'
    input:
    tuple path(qc), path(calling), path(mitochondria), path(phasing), path(haplotag_outputs)
    path helper
    output:
    path("${params.sample_id}.summary.*")
    script:
    """
    python3 ${sq(helper)} summary --qc ${sq(qc)} --calling ${sq(calling)} \
        --mitochondria ${sq(mitochondria)} --phasing ${sq(phasing)} --sample ${sq(params.sample_id)} \
        --output-prefix ${sq(params.sample_id)}
    """
}
