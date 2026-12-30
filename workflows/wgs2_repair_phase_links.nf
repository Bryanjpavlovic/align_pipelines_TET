nextflow.enable.dsl=2

def q(x) { "'" + x.toString().replace("'", "'\"'\"'") + "'" }

process EVIDENCE {
    cpus 4
    memory '12 GB'
    input:
    path bam
    path bai
    path driver
    path manifest
    output:
    tuple path('evidence.bam'), path('evidence.bam.bai'), emit: evidence
    path 'excluded.bam', emit: excluded
    path 'evidence.json', emit: metrics
    script:
    """
    python ${q(driver)} evidence --bam ${q(bam)} --threads ${task.cpus}
    """
}

process REPHASE {
    tag "${chrom}"
    cpus 4
    memory '24 GB'
    maxForks 4
    input:
    val chrom
    tuple path(bam), path(bai)
    path reference
    path fai
    path par
    path helper
    path worker
    path manifest
    output:
    path "phase_${chrom}"
    script:
    """
    python ${q(worker)} phase --root ${q(params.root)} --manifest ${q(manifest)} --contig ${q(chrom)} \
        --evidence-bam ${q(bam)} --reference ${q(reference)} --par-bed ${q(par)} \
        --helper ${q(helper)} --outdir phase_${chrom} --threads ${task.cpus}
    """
}

process GATHER {
    cpus 4
    memory '24 GB'
    publishDir "${params.run}/results", mode: 'symlink'
    input:
    path chromosomes, stageAs: 'chromosomes/*'
    path helper
    path worker
    path driver
    path targets
    path manifest
    output:
    path 'phase'
    script:
    """
    python ${q(worker)} gather --root ${q(params.root)} --manifest ${q(manifest)} \
        --chromosome-dirs ${chromosomes.collect { q(it) }.join(' ')} \
        --helper ${q(helper)} --outdir phase --threads ${task.cpus}
    python ${q(driver)} verify --vcf phase/WGS_2.reads.vcf.gz --targets ${q(targets)} --out phase/known_blocks.json
    """
}

process HAPLOTAG {
    cpus 4
    memory '24 GB'
    publishDir "${params.run}/results", mode: 'symlink'
    input:
    path phase
    tuple path(bam), path(bai)
    path excluded
    path reference
    path fai
    path helper
    path driver
    path evidence_metrics
    path manifest
    output:
    path 'haplotag'
    script:
    """
    python ${q(driver)} haplotag --vcf ${q(phase.toString() + '/WGS_2.reads.vcf.gz')} \
        --bam ${q(bam)} --excluded ${q(excluded)} --reference ${q(reference)} \
        --helper ${q(helper)} --evidence-metrics ${q(evidence_metrics)} --threads ${task.cpus}
    """
}

process REPORT {
    cpus 1
    memory '4 GB'
    publishDir "${params.run}/results", mode: 'copy'
    input:
    path phase
    path haplotag
    path evidence_metrics
    path driver
    path manifest
    output:
    path 'WGS2_phase_repair_results.zip'
    path 'repair_report.txt'
    script:
    """
    python ${q(driver)} report --phase ${q(phase)} --haplotag ${q(haplotag)} \
        --evidence-metrics ${q(evidence_metrics)} --manifest ${q(manifest)}
    """
}

workflow {
    def manifest = file(params.manifest, checkIfExists: true)
    def driver = file("${projectDir}/repair_phase_links.py", checkIfExists: true)
    def worker = file("${projectDir}/repair_phase_worker.py", checkIfExists: true)
    def helper = file("${projectDir}/phase_variants.py", checkIfExists: true)
    def reference = file("${params.root}/reference/reference.fa", checkIfExists: true)
    def fai = file("${params.root}/reference/reference.fa.fai", checkIfExists: true)
    def par = file(params.par_bed, checkIfExists: true)
    def targets = file("${projectDir}/diagnosed_blocks.json", checkIfExists: true)
    EVIDENCE(file("${params.root}/WGS_2.bam"), file("${params.root}/WGS_2.bam.bai"), driver, manifest)
    def chroms = Channel.fromList((1..22).collect { "chr${it}" } + ['chrX'])
    REPHASE(chroms, EVIDENCE.out.evidence, reference, fai, par, helper, worker, manifest)
    GATHER(REPHASE.out.collect(), helper, worker, driver, targets, manifest)
    HAPLOTAG(GATHER.out, EVIDENCE.out.evidence, EVIDENCE.out.excluded, reference, fai, helper, driver, EVIDENCE.out.metrics, manifest)
    REPORT(GATHER.out, HAPLOTAG.out, EVIDENCE.out.metrics, driver, manifest)
}
