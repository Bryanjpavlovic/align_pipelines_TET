#!/usr/bin/env nextflow
nextflow.enable.dsl=2

include { COHORT_MAPPING } from './workflows/cohort_mapping.nf'

def sq(value) { "'" + value.toString().replace("'", "'\"'\"'") + "'" }
def paths(values) { values.collect { sq(it) }.join(' ') }
def refInfo(directory) { new groovy.json.JsonSlurper().parseText(directory.resolve('reference_manifest.json').text) }
def nuclearFor(meta, info) { info.nuclear_contigs.findAll { !(meta.sex == 'female' && it == info.y_contig) } }

process COHORT_REFERENCE {
    tag { ref_id }
    publishDir "${params.output_directory}/references", mode: 'copy', saveAs: { name -> name == 'reference' ? ref_id : null }
    input:
    tuple val(ref_id), val(species), path(graph_fasta)
    path helper
    path settings
    output:
    tuple val(ref_id), path('reference')
    script:
    """
    python ${sq(helper)} prepare --species ${sq(species)} --graph-fasta ${sq(graph_fasta)} \
        --output-dir reference --threads ${task.cpus}
    """
}

process HUMAN_PANEL {
    tag { ref_id }
    publishDir "${params.output_directory}/resources/${ref_id}", mode: 'copy', saveAs: { it.replaceFirst(/^resources\//, '') }
    input:
    val ref_id
    path helper
    tuple path(local_panel, stageAs:'supplied/*'), path(local_panel_index, stageAs:'supplied/*')
    output:
    tuple val(ref_id), path('resources/panel.bcf'), path('resources/panel.bcf.csi')
    script:
    def supplied = local_panel ? "--panel ${sq(local_panel)}" : ''
    """
    python ${sq(helper)} panel --output-dir resources ${supplied}
    """
}

process HUMAN_MAPS {
    tag { ref_id }
    publishDir "${params.output_directory}/resources/${ref_id}", mode: 'copy', saveAs: { it.replaceFirst(/^resources\//, '') }
    input:
    val ref_id
    path helper
    output:
    tuple val(ref_id), path('resources/maps')
    script:
    """
    python ${sq(helper)} maps --output-dir resources
    """
}

process HUMAN_QC_ASSETS {
    tag { ref_id }
    publishDir "${params.output_directory}/resources/${ref_id}", mode: 'copy'
    input:
    tuple val(ref_id), path(panel), path(panel_index), path(reference_dir)
    path helper
    output:
    tuple val(ref_id), path('qc_assets')
    script:
    """
    python ${sq(helper)} qc-assets --panel ${sq(panel)} --reference ${sq(reference_dir.resolve('reference.fa'))} \
        --output-dir qc_assets --threads ${task.cpus}
    """
}

process CALL_EXAMPLES {
    tag { "${meta.sample}:${chrom}" }
    input:
    tuple val(meta), val(chrom), path(bam), path(bai), path(reference_dir)
    path helper
    output:
    tuple val(meta), val(chrom), path(bam), path(bai), path(reference_dir), path("${meta.sample}.${chrom}.examples")
    script:
    """
    python ${sq(helper)} nuclear --stage examples --chrom ${sq(chrom)} --sample ${sq(meta.sample)} --sex ${sq(meta.sex)} \
        --reference ${sq(reference_dir.resolve('reference.fa'))} --reference-manifest ${sq(reference_dir.resolve('reference_manifest.json'))} \
        --bam ${sq(bam)} --deepvariant-root ${sq(params.deepvariant_root)} \
        --threads ${task.cpus} --output-prefix ${sq(meta.sample + '.' + chrom)}
    """
}

process CALL_INFERENCE {
    tag { "${meta.sample}:${chrom}" }
    input:
    tuple val(meta), val(chrom), path(bam), path(bai), path(reference_dir), path(examples)
    path helper
    output:
    tuple val(meta), val(chrom), path(bam), path(bai), path(reference_dir), path(examples), path("${meta.sample}.${chrom}.inference.tfrecord.gz")
    script:
    """
    python ${sq(helper)} nuclear --stage inference --chrom ${sq(chrom)} --sample ${sq(meta.sample)} --sex ${sq(meta.sex)} \
        --reference ${sq(reference_dir.resolve('reference.fa'))} --reference-manifest ${sq(reference_dir.resolve('reference_manifest.json'))} \
        --bam ${sq(bam)} --deepvariant-root ${sq(params.deepvariant_root)} --examples-dir ${sq(examples)} \
        --threads ${task.cpus} --output-prefix ${sq(meta.sample + '.' + chrom)}
    """
}

process CALL_POSTPROCESS {
    tag { "${meta.sample}:${chrom}" }
    publishDir "${params.output_directory}/samples/${meta.sample}/calls/chromosomes", mode: 'copy'
    input:
    tuple val(meta), val(chrom), path(bam), path(bai), path(reference_dir), path(examples), path(inference)
    path helper
    output:
    tuple val(meta), val(chrom), path("${meta.sample}.${chrom}.normalized.vcf.gz"), path("${meta.sample}.${chrom}.normalized.vcf.gz.tbi"),
        path("${meta.sample}.${chrom}.g.vcf.gz"), path("${meta.sample}.${chrom}.g.vcf.gz.tbi"), path(reference_dir), emit: calls
    path("${meta.sample}.${chrom}.raw.vcf.gz*"), emit: raw
    tuple val(meta), path("${meta.sample}.${chrom}.calling.json"), emit: metrics
    path("${meta.sample}.${chrom}.bcftools.stats.txt"), emit: stats
    script:
    """
    python ${sq(helper)} nuclear --stage postprocess --chrom ${sq(chrom)} --sample ${sq(meta.sample)} --sex ${sq(meta.sex)} \
        --reference ${sq(reference_dir.resolve('reference.fa'))} --reference-manifest ${sq(reference_dir.resolve('reference_manifest.json'))} \
        --bam ${sq(bam)} --deepvariant-root ${sq(params.deepvariant_root)} --examples-dir ${sq(examples)} \
        --inference-file ${sq(inference)} --threads ${task.cpus} --output-prefix ${sq(meta.sample + '.' + chrom)}
    """
}

process CALL_GATHER {
    tag { meta.sample }
    publishDir "${params.output_directory}/samples/${meta.sample}/calls", mode: 'copy'
    input:
    tuple val(meta), path(vcfs), path(indexes), path(gvcfs), path(gindexes), path(reference_dir)
    path helper
    output:
    tuple val(meta), path("${meta.sample}.nuclear.normalized.vcf.gz"), path("${meta.sample}.nuclear.normalized.vcf.gz.tbi"), path(reference_dir), emit: master
    path("${meta.sample}.nuclear.g.vcf.gz*"), emit: gvcf
    tuple val(meta), path("${meta.sample}.nuclear.calling.json"), emit: metrics
    script:
    """
    python ${sq(helper)} gather --reference ${sq(reference_dir.resolve('reference.fa'))} \
        --reference-manifest ${sq(reference_dir.resolve('reference_manifest.json'))} --sample ${sq(meta.sample)} --sex ${sq(meta.sex)} \
        --vcfs ${paths(vcfs)} --gvcfs ${paths(gvcfs)} --threads ${task.cpus} --output-prefix ${sq(meta.sample + '.nuclear')}
    """
}

process MITOCHONDRIA {
    tag { meta.sample }
    publishDir "${params.output_directory}/samples/${meta.sample}/calls/mitochondria", mode: 'copy'
    input:
    tuple val(meta), path(bam), path(bai), val(stats), path(reference_dir)
    path helper
    output:
    tuple val(meta), path("${meta.sample}.mitochondria.calling.json"), emit: metrics
    path("${meta.sample}.mitochondria.*vcf.gz*"), emit: variants
    path("${meta.sample}.mitochondria.pileup.bcf*"), emit: pileup
    path("${meta.sample}.mitochondria.read_counts.tsv"), emit: counts
    script:
    """
    python ${sq(helper)} mitochondria --reference ${sq(reference_dir.resolve('reference.fa'))} \
        --reference-manifest ${sq(reference_dir.resolve('reference_manifest.json'))} --bam ${sq(bam)} --sample ${sq(meta.sample)} \
        --threads ${task.cpus} --output-prefix ${sq(meta.sample + '.mitochondria')}
    """
}

process EVIDENCE {
    tag { meta.sample }
    input:
    tuple val(meta), path(bam), path(bai), val(stats), path(reference_dir)
    path helper
    output:
    tuple val(meta), path('evidence'), path(reference_dir)
    script:
    """
    python ${sq(helper)} evidence --bam ${sq(bam)} --sample ${sq(meta.sample)} --threads ${task.cpus} --outdir evidence
    """
}

process PHASE {
    tag { "${meta.sample}:${chrom}" }
    publishDir "${params.output_directory}/samples/${meta.sample}/phasing/chromosomes", mode: 'copy', saveAs: { it.replaceFirst(/^phase\//, '') }
    input:
    tuple val(meta), val(chrom), path(vcf), path(vindex), path(gvcf), path(gindex), path(reference_dir), path(evidence),
        path(panel), path(panel_index), path(maps)
    path helper
    output:
    tuple val(meta), val(chrom), path("phase/${meta.sample}.${chrom}.phased.vcf.gz"), path("phase/${meta.sample}.${chrom}.phased.vcf.gz.csi"),
        path("phase/${meta.sample}.${chrom}.population.vcf.gz"), path("phase/${meta.sample}.${chrom}.population.vcf.gz.csi"),
        path("phase/${meta.sample}.${chrom}.reads.vcf.gz"), path("phase/${meta.sample}.${chrom}.reads.vcf.gz.csi"),
        path("phase/${meta.sample}.${chrom}.phase_metrics.json"), emit: calls
    path('phase/*.log'), optional: true, emit: logs
    script:
    def population = meta.species == 'human' ? "--panel ${sq(panel)} --map ${sq(maps.resolve(chrom + '.gmap.gz'))}" : '--read-only'
    if (meta.species == 'human' && chrom == meta.x_contig)
        population += " --par1-map ${sq(maps.resolve('PAR1.gmap.gz'))} --par2-map ${sq(maps.resolve('PAR2.gmap.gz'))}"
    """
    python ${sq(helper)} --vcf ${sq(vcf)} --gvcf ${sq(gvcf)} --bam ${sq(evidence.resolve('evidence.bam'))} \
        --reference ${sq(reference_dir.resolve('reference.fa'))} --reference-manifest ${sq(reference_dir.resolve('reference_manifest.json'))} \
        --contig ${sq(chrom)} --sample ${sq(meta.sample)} --sex ${sq(meta.sex)} ${population} \
        --threads ${task.cpus} --aux-min-gq ${params.aux_min_gq} --aux-min-mac ${params.aux_min_mac} --outdir phase
    """
}

process PHASE_GATHER {
    tag { meta.sample }
    publishDir "${params.output_directory}/samples/${meta.sample}/phasing", mode: 'copy', saveAs: { it.replaceFirst(/^phase\//, '') }
    input:
    tuple val(meta), path(master), path(master_index), path(reference_dir), path(phased), path(phased_indexes),
        path(population), path(population_indexes), path(reads), path(read_indexes), path(metrics)
    path helper
    output:
    tuple val(meta), path("phase/${meta.sample}.reads.vcf.gz"), path("phase/${meta.sample}.reads.vcf.gz.csi"), path(reference_dir), emit: reads
    path("phase/${meta.sample}.phased.vcf.gz*"), emit: phased
    path("phase/${meta.sample}.population.vcf.gz*"), emit: population
    tuple val(meta), path("phase/${meta.sample}.phase_summary.json"), emit: metrics
    script:
    """
    python ${sq(helper)} gather --master ${sq(master)} --sample ${sq(meta.sample)} --sex ${sq(meta.sex)} \
        --reference-manifest ${sq(reference_dir.resolve('reference_manifest.json'))} --outdir phase \
        --phased ${paths(phased)} --population ${paths(population)} --reads ${paths(reads)} --metrics ${paths(metrics)} --threads ${task.cpus}
    """
}

process HAPLOTAG_CHROM {
    tag { "${meta.sample}:${chrom}" }
    input:
    tuple val(meta), val(chrom), path(vcf), path(vindex), path(reference_dir), path(evidence)
    path helper
    output:
    tuple val(meta), val(chrom), path("tag/${meta.sample}.${chrom}.read_haplotag.bam"), path("tag/${meta.sample}.${chrom}.read_haplotag.bam.bai"),
        path("tag/${meta.sample}.${chrom}.read_haplotag.json")
    script:
    """
    python ${sq(helper)} haplotag-chrom --vcf ${sq(vcf)} --bam ${sq(evidence.resolve('evidence.bam'))} \
        --reference ${sq(reference_dir.resolve('reference.fa'))} --reference-manifest ${sq(reference_dir.resolve('reference_manifest.json'))} \
        --sample ${sq(meta.sample)} --contig ${sq(chrom)} --threads ${task.cpus} --outdir tag
    """
}

process HAPLOTAG_GATHER {
    tag { meta.sample }
    publishDir "${params.output_directory}/samples/${meta.sample}/phasing", mode: 'copy', saveAs: { it.replaceFirst(/^haplotag\//, '') }
    input:
    tuple val(meta), path(bams), path(indexes), path(metrics), path(evidence), path(reference_dir)
    path helper
    output:
    path('haplotag/*.bam*'), emit: bams
    tuple val(meta), path("haplotag/${meta.sample}.read_haplotag.json"), emit: metrics
    path('haplotag/*.log'), optional: true, emit: logs
    script:
    """
    python ${sq(helper)} haplotag-gather --bams ${paths(bams)} --metrics ${paths(metrics)} \
        --excluded ${sq(evidence.resolve('excluded.bam'))} --evidence-metrics ${sq(evidence.resolve('evidence.json'))} \
        --reference-manifest ${sq(reference_dir.resolve('reference_manifest.json'))} --sample ${sq(meta.sample)} \
        --threads ${task.cpus} --outdir haplotag
    """
}

process SAMPLE_QC {
    tag { meta.sample }
    publishDir "${params.output_directory}/samples/${meta.sample}/qc", mode: 'copy', saveAs: { it.replaceFirst(/^qc\//, '') }
    input:
    tuple val(meta), path(bam), path(bai), val(stats), path(reference_dir), path(assets)
    path helper
    output:
    tuple val(meta), path("qc/${meta.sample}.qc.json"), emit: metrics
    path('qc/*'), emit: reports
    script:
    def lanes = meta.lanes.collect { "--lane-rg ${sq(it.id + '=' + it.rg_id)}" }.join(' ')
    def extras = assets ? "--assets ${sq(assets)}" : ''
    """
    mkdir -p qc
    python ${sq(helper)} run --bam ${sq(bam)} --reference ${sq(reference_dir.resolve('reference.fa'))} \
        --reference-manifest ${sq(reference_dir.resolve('reference_manifest.json'))} --sample ${sq(meta.sample)} --sex ${sq(meta.sex)} \
        --output-prefix ${sq('qc/' + meta.sample)} --threads ${task.cpus} ${extras} ${lanes}
    """
}

process SUMMARY {
    tag { meta.sample }
    publishDir "${params.output_directory}/samples/${meta.sample}", mode: 'copy'
    input:
    tuple val(meta), path(qc), path(calling), path(mitochondria), path(phasing), path(haplotag)
    path helper
    output:
    tuple val(meta), path("${meta.sample}.summary.json"), path("${meta.sample}.summary.md")
    script:
    """
    python ${sq(helper)} summary --qc ${sq(qc)} --calling ${sq(calling)} --mitochondria ${sq(mitochondria)} \
        --phasing ${sq(phasing)} --haplotag ${sq(haplotag)} --sample ${sq(meta.sample)} --output-prefix ${sq(meta.sample)}
    """
}

process REPORT {
    publishDir "${params.output_directory}", mode: 'copy'
    input:
    path summaries
    path helper
    output:
    path('WGS_cohort_results.zip')
    script:
    """
    python ${sq(helper)} --summaries ${paths(summaries)} --output WGS_cohort_results.zip
    """
}

workflow {
    def referenceHelper = file("${projectDir}/scripts/wgs_phasing/cohort_reference.py", checkIfExists:true)
    def referenceSettings = file("${projectDir}/scripts/wgs_phasing/cohort_reference_config.json", checkIfExists:true)
    def samples = Channel.fromList(params.samples)
    def references
    def marked
    if (params.stage == 'analysis') {
        references = Channel.fromList(params.references).map { r -> tuple(r.ref_id, file("${params.output_directory}/references/${r.ref_id}", checkIfExists:true)) }
        marked = samples.map { m -> tuple(m, file("${params.output_directory}/samples/${m.sample}/mapping/${m.sample}.bam", checkIfExists:true),
            file("${params.output_directory}/samples/${m.sample}/mapping/${m.sample}.bam.bai", checkIfExists:true), []) }
    } else {
        references = COHORT_REFERENCE(Channel.fromList(params.references).map { r -> tuple(r.ref_id, r.species, file(r.graph_fasta, checkIfExists:true)) }, referenceHelper, referenceSettings)
        if (params.stage != 'reference') marked = COHORT_MAPPING(samples, references).marked
    }
    if (params.stage in ['all', 'analysis']) {
        def callHelper = file("${projectDir}/scripts/wgs_phasing/cohort_call_variants.py", checkIfExists:true)
        def phaseHelper = file("${projectDir}/scripts/wgs_phasing/cohort_phase_variants.py", checkIfExists:true)
        def qcHelper = file("${projectDir}/scripts/wgs_phasing/cohort_qc.py", checkIfExists:true)
        def resourceHelper = file("${projectDir}/scripts/wgs_phasing/cohort_prepare_resources.py", checkIfExists:true)
        def reportHelper = file("${projectDir}/scripts/wgs_phasing/cohort_report.py", checkIfExists:true)
        def humanIds = params.references.findAll { it.species == 'human' }.collect { it.ref_id }
        def suppliedPanel = params.panel_bcf ? Channel.value(tuple(file(params.panel_bcf,checkIfExists:true),file(params.panel_bcf + '.csi',checkIfExists:true))) : Channel.value(tuple([],[]))
        def panels = HUMAN_PANEL(Channel.fromList(humanIds), resourceHelper, suppliedPanel)
        def maps = HUMAN_MAPS(Channel.fromList(humanIds), resourceHelper)
        def humanResources = panels.join(maps)
        def assets = HUMAN_QC_ASSETS(panels.join(references), resourceHelper)
        def ready = marked.map { m,b,bi,s -> tuple(m.ref_id,m,b,bi,s) }.combine(references, by:0).map { id,m,b,bi,s,r ->
            def info = refInfo(r); def selected = nuclearFor(m,info)
            tuple(m + [x_contig:info.x_contig, nuclear_count:selected.size(),
                phase_count:selected.count { it != info.y_contig }, reference_count:info.lengths.size()],b,bi,s,r)
        }
        def evidence = EVIDENCE(ready, phaseHelper)
        def examples = CALL_EXAMPLES(ready.flatMap { m,b,bi,s,r -> nuclearFor(m,refInfo(r)).collect { c -> tuple(m,c,b,bi,r) } }, callHelper)
        def inference = CALL_INFERENCE(examples, callHelper)
        def called = CALL_POSTPROCESS(inference, callHelper)
        def orderedCalls = called.calls.map { m,c,v,vi,g,gi,r -> tuple(groupKey(m,m.nuclear_count),c,v,vi,g,gi,r) }
            .groupTuple().map { key,cs,vs,vis,gs,gis,rs ->
            def m = key.groupTarget
            def order = nuclearFor(m,refInfo(rs[0])); def indexes = order.collect { cs.indexOf(it) }
            if (cs.size() != order.size() || indexes.any { it < 0 }) error("Missing nuclear calls for ${m.sample}")
            tuple(m,indexes.collect {vs[it]},indexes.collect {vis[it]},indexes.collect {gs[it]},indexes.collect {gis[it]},rs[indexes[0]])
        }
        def master = CALL_GATHER(orderedCalls, callHelper)
        def mt = MITOCHONDRIA(ready, callHelper)
        def evidenceBySample = evidence.map { m,e,r -> tuple(m.sample,e) }
        def phaseBase = called.calls.filter { m,c,v,vi,g,gi,r -> c != refInfo(r).y_contig }
            .map { m,c,v,vi,g,gi,r -> tuple(m.sample,m,c,v,vi,g,gi,r) }.combine(evidenceBySample, by:0)
            .map { sid,m,c,v,vi,g,gi,r,e -> tuple(m,c,v,vi,g,gi,r,e) }
        def humanPhase = phaseBase.filter { row -> row[0].species == 'human' }
            .map { row -> tuple(row[0].ref_id,*row) }.combine(humanResources, by:0)
            .map { id,m,c,v,vi,g,gi,r,e,p,pi,mapsdir -> tuple(m,c,v,vi,g,gi,r,e,p,pi,mapsdir) }
        def apePhase = phaseBase.filter { row -> row[0].species != 'human' }.map { row -> tuple(*row,[],[],[]) }
        def phased = PHASE(humanPhase.mix(apePhase), phaseHelper)
        def groupedPhase = phased.calls.map { m,c,p,pi,pop,popi,r,ri,j -> tuple(groupKey(m,m.phase_count),c,p,pi,pop,popi,r,ri,j) }
            .groupTuple().map { key,cs,ps,pis,pops,popis,reads,ris,metrics ->
            def m = key.groupTarget
            def order = cs.indices.toList().sort { a,b -> cs[a] <=> cs[b] }
            tuple(m,order.collect{ps[it]},order.collect{pis[it]},order.collect{pops[it]},order.collect{popis[it]},
                order.collect{reads[it]},order.collect{ris[it]},order.collect{metrics[it]})
        }
        def fullPhase = PHASE_GATHER(master.master.join(groupedPhase), phaseHelper)
        def tagInputs = fullPhase.reads.join(evidence.map { m,e,r -> tuple(m,e) })
            .flatMap { m,v,vi,r,e -> refInfo(r).lengths.keySet().collect { c -> tuple(m,c,v,vi,r,e) } }
        def tags = HAPLOTAG_CHROM(tagInputs, phaseHelper)
        def tagGroups = tags.map { m,c,b,bi,j -> tuple(groupKey(m,m.reference_count),c,b,bi,j) }.groupTuple()
            .map { key,cs,bs,bis,js ->
                def order = cs.indices.toList().sort { a,b -> cs[a] <=> cs[b] }
                tuple(key.groupTarget,order.collect{bs[it]},order.collect{bis[it]},order.collect{js[it]})
            }
            .join(evidence)
        def fullTags = HAPLOTAG_GATHER(tagGroups, phaseHelper)
        def humanQc = ready.filter { row -> row[0].species == 'human' }.map { row -> tuple(row[0].ref_id,*row) }.combine(assets, by:0)
            .map { id,m,b,bi,s,r,a -> tuple(m,b,bi,s,r,a) }
        def apeQc = ready.filter { row -> row[0].species != 'human' }.map { row -> tuple(*row,[]) }
        def qc = SAMPLE_QC(humanQc.mix(apeQc), qcHelper)
        def summaryInputs = qc.metrics.join(master.metrics).join(mt.metrics).join(fullPhase.metrics).join(fullTags.metrics)
        def summary = SUMMARY(summaryInputs, qcHelper)
        REPORT(summary.flatMap { m,j,md -> [j,md] }.collect().map { files -> files.sort { it.name } }, reportHelper)
    }
}
