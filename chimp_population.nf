#!/usr/bin/env nextflow
nextflow.enable.dsl=2

def sq(value) { "'" + value.toString().replace("'", "'\"'\"'") + "'" }
def paths(values) { values.collect { sq(it) }.join(' ') }

process CHIMP_PANEL_DOWNLOAD {
    publishDir "${params.output_directory}/resources", mode: 'copy'
    input:
    path helper
    path sources
    output:
    path 'assets'
    script:
    """
    python ${sq(helper)} download --output-dir assets
    """
}

process CHIMP_PANEL_CHROMOSOME {
    tag { chrom }
    publishDir "${params.output_directory}/resources/chromosomes", mode: 'copy', saveAs: { it == 'panel' ? chrom : null }
    input:
    val chrom
    path assets
    path reference_dir
    path helper
    path sources
    path resources
    output:
    tuple val(chrom), path('panel')
    script:
    """
    python ${sq(helper)} chromosome --assets ${sq(assets)} \
        --reference ${sq(reference_dir.resolve('reference.fa'))} \
        --reference-manifest ${sq(reference_dir.resolve('reference_manifest.json'))} \
        --contig ${sq(chrom)} --population ${sq(params.population)} --threads ${task.cpus} --output-dir panel
    """
}

process CHIMP_POPULATION_PHASE {
    tag { "${meta.sample}:${chrom}" }
    publishDir "${params.output_directory}/samples/${meta.sample}/phasing/chromosomes", mode: 'copy', saveAs: { it.replaceFirst(/^phase\//, '') }
    input:
    tuple val(meta), val(chrom), path(vcf), path(vcf_index), path(gvcf), path(gvcf_index), path(reads), path(reads_index), path(panel_dir)
    path reference_dir
    path helper
    path dependencies
    path beagle_jar
    output:
    tuple val(meta), val(chrom), path("phase/${meta.sample}.${chrom}.phased.vcf.gz"), path("phase/${meta.sample}.${chrom}.phased.vcf.gz.csi"),
        path("phase/${meta.sample}.${chrom}.population.vcf.gz"), path("phase/${meta.sample}.${chrom}.population.vcf.gz.csi"),
        path("phase/${meta.sample}.${chrom}.reads.vcf.gz"), path("phase/${meta.sample}.${chrom}.reads.vcf.gz.csi"),
        path("phase/${meta.sample}.${chrom}.phase_metrics.json")
    script:
    """
    python ${sq(helper)} --vcf ${sq(vcf)} --gvcf ${sq(gvcf)} --reads ${sq(reads)} \
        --reference ${sq(reference_dir.resolve('reference.fa'))} \
        --reference-manifest ${sq(reference_dir.resolve('reference_manifest.json'))} \
        --panel ${sq(panel_dir.resolve('panel.bcf'))} --map ${sq(panel_dir.resolve('genetic_map.txt'))} \
        --panel-metadata ${sq(panel_dir.resolve('panel.json'))} --contig ${sq(chrom)} \
        --sample ${sq(meta.sample)} --sex ${sq(meta.sex)} --threads ${task.cpus} --outdir phase \
        --beagle-jar ${sq(beagle_jar)} --java-memory-gb ${params.java_memory_gb}
    """
}

process CHIMP_POPULATION_GATHER {
    tag { meta.sample }
    publishDir "${params.output_directory}/samples/${meta.sample}/phasing", mode: 'copy', saveAs: { it.replaceFirst(/^phase\//, '') }
    input:
    tuple val(meta), path(phased), path(phased_indexes), path(population), path(population_indexes), path(reads), path(reads_indexes), path(metrics), path(master), path(master_index)
    path reference_dir
    path helper
    output:
    path 'phase/*'
    tuple val(meta), path("phase/${meta.sample}.phase_summary.json"), emit: summaries
    script:
    """
    python ${sq(helper)} gather --master ${sq(master)} \
        --reference-manifest ${sq(reference_dir.resolve('reference_manifest.json'))} \
        --sample ${sq(meta.sample)} --sex ${sq(meta.sex)} --threads ${task.cpus} --outdir phase \
        --phased ${paths(phased)} --population ${paths(population)} --reads ${paths(reads)} --metrics ${paths(metrics)}
    """
}

process CHIMP_POPULATION_REPORT {
    publishDir "${params.output_directory}", mode: 'copy', saveAs: { it.replaceFirst(/^report\//, '') }
    input:
    path summaries
    path plan
    path helper
    output:
    path 'report/*'
    script:
    """
    python ${sq(helper)} --report-plan ${sq(plan)} --summaries ${paths(summaries)} --report-dir report
    """
}

workflow {
    def reference = Channel.value(file(params.reference_directory, checkIfExists:true))
    def prepare = file("${projectDir}/scripts/wgs_phasing/prepare_chimp_panel.py", checkIfExists:true)
    def settings = file("${projectDir}/scripts/wgs_phasing/chimp_population_sources.json", checkIfExists:true)
    def resources = file("${projectDir}/scripts/wgs_phasing/resources", checkIfExists:true)
    def phaseHelper = file("${projectDir}/scripts/wgs_phasing/chimp_population_phase.py", checkIfExists:true)
    def originalPhase = file("${projectDir}/scripts/wgs_phasing/cohort_phase_variants.py", checkIfExists:true)
    def originalCaller = file("${projectDir}/scripts/wgs_phasing/cohort_call_variants.py", checkIfExists:true)
    def launcher = file("${projectDir}/scripts/wgs_phasing/submit_chimp_population.py", checkIfExists:true)
    def assets = CHIMP_PANEL_DOWNLOAD(prepare, settings)
    def panels = CHIMP_PANEL_CHROMOSOME(Channel.fromList(params.autosomes), assets, reference, prepare, settings,resources)
    def calls = Channel.fromList(params.samples).flatMap { s -> s.chromosomes.collect { c ->
        tuple(c.contig, [sample:s.sample, sex:s.sex, species:s.species], c.vcf,c.vcf_index,c.gvcf,c.gvcf_index,c.reads,c.reads_index)
    } }
    def phaseInputs = calls.combine(panels, by:0).map { c,m,v,vi,g,gi,r,ri,p -> tuple(m,c,file(v),file(vi),file(g),file(gi),file(r),file(ri),p) }
    def phased = CHIMP_POPULATION_PHASE(phaseInputs, reference, phaseHelper, [originalPhase, originalCaller],file(params.beagle_jar,checkIfExists:true))
    def xProducts = Channel.fromList(params.samples).map { s ->
        def x = s.x_products
        tuple([sample:s.sample, sex:s.sex, species:s.species], x.contig,
            file(x.phased),file(x.phased_index),file(x.population),file(x.population_index),
            file(x.reads),file(x.reads_index),file(x.metrics))
    }
    def complete = phased.mix(xProducts).map { m,c,p,pi,pop,popi,r,ri,j ->
        tuple(groupKey(m, params.autosomes.size()+1),c,p,pi,pop,popi,r,ri,j)
    }.groupTuple().map { key,cs,ps,pis,pops,popis,rs,ris,js ->
        def m = key.groupTarget
        def order = (params.autosomes + [params.x_contig]).collect { cs.indexOf(it) }
        if (cs.size() != order.size() || order.any { it < 0 } || cs.unique(false).size() != cs.size()) error("Missing/duplicated chromosome phases for ${m.sample}")
        def source = params.samples.find { it.sample == m.sample }
        tuple(m,order.collect{ps[it]},order.collect{pis[it]},order.collect{pops[it]},order.collect{popis[it]},
            order.collect{rs[it]},order.collect{ris[it]},order.collect{js[it]},file(source.master),file(source.master_index))
    }
    def gathered = CHIMP_POPULATION_GATHER(complete, reference, originalPhase)
    def summaries = gathered.summaries.map { m,j -> j }.collect().map { it.sort { a,b -> a.name <=> b.name } }
    CHIMP_POPULATION_REPORT(summaries,file(params.plan_file, checkIfExists:true),launcher)
}
