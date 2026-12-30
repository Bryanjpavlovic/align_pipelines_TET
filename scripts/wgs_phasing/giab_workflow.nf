#!/usr/bin/env nextflow
nextflow.enable.dsl=2

// The launcher snapshots these existing cohort modules without editing them.
include { COHORT_MAPPING } from './workflows/cohort_mapping.nf'

def gq(value) { "'" + value.toString().replace("'", "'\"'\"'") + "'" }
def gpaths(values) { values.collect { gq(it) }.join(' ') }
def gindex(value) {
    def selected = ['.csi', '.tbi'].collect { file(value.toString() + it) }.find { it.exists() }
    if (!selected) error("Missing variant index: ${value}")
    selected
}

process DOWNLOAD {
    tag { key }
    input:
    tuple val(key), val(asset)
    path(manifest, stageAs: 'assets.json')
    path helper
    output:
    tuple val(key), path("${asset.name}")
    script:
    def target = "${params.output_directory}/inputs/${asset.name}"
    """
    python ${gq(helper)} download --manifest ${gq(manifest)} --key ${gq(key)} --output ${gq(target)}
    if [[ -L ${gq(asset.name)} ]]; then
        [[ "\$(readlink ${gq(asset.name)})" == ${gq(target)} ]]
    else
        [[ ! -e ${gq(asset.name)} ]]
        ln -s ${gq(target)} ${gq(asset.name)}
    fi
    """
}

process PREPARE_TRUTH {
    input:
    tuple path(truth), path(bed)
    path reference_dir
    path(manifest, stageAs: 'assets.json')
    path helper
    output:
    path('benchmark_assets')
    script:
    """
    python ${gq(helper)} prepare-truth --manifest ${gq(manifest)} --truth ${gq(truth)} --bed ${gq(bed)} \
        --reference-dir ${gq(reference_dir)} --rtg ${gq(params.rtg)} --threads ${task.cpus} --output-dir benchmark_assets
    """
}

process CHECK_PAIR {
    input:
    tuple path(r1), path(r2), path(benchmark_assets)
    path helper
    output:
    tuple path(r1), path(r2), path('pair.json'), path(benchmark_assets)
    script:
    """
    python ${gq(helper)} check-pair --r1 ${gq(r1)} --r2 ${gq(r2)} --output pair.json
    """
}

process CALL_EXAMPLES {
    tag { "${meta.sample}:${chrom}" }
    input:
    tuple val(meta), val(chrom), path(bam), path(bai), path(reference_dir), path(benchmark_assets)
    path helper
    output:
    tuple val(meta), val(chrom), path(bam), path(bai), path(reference_dir), path(benchmark_assets), path("${meta.sample}.${chrom}.examples")
    script:
    """
    python ${gq(helper)} nuclear --stage examples --chrom ${gq(chrom)} --sample ${gq(meta.sample)} --sex ${gq(meta.sex)} \
        --reference ${gq(reference_dir.resolve('reference.fa'))} --reference-manifest ${gq(reference_dir.resolve('reference_manifest.json'))} \
        --bam ${gq(bam)} --deepvariant-root ${gq(params.deepvariant_root)} \
        --threads ${task.cpus} --output-prefix ${gq(meta.sample + '.' + chrom)}
    """
}

process CALL_INFERENCE {
    tag { "${meta.sample}:${chrom}" }
    input:
    tuple val(meta), val(chrom), path(bam), path(bai), path(reference_dir), path(benchmark_assets), path(examples)
    path helper
    output:
    tuple val(meta), val(chrom), path(bam), path(bai), path(reference_dir), path(benchmark_assets), path(examples), path("${meta.sample}.${chrom}.inference.tfrecord.gz")
    script:
    """
    python ${gq(helper)} nuclear --stage inference --chrom ${gq(chrom)} --sample ${gq(meta.sample)} --sex ${gq(meta.sex)} \
        --reference ${gq(reference_dir.resolve('reference.fa'))} --reference-manifest ${gq(reference_dir.resolve('reference_manifest.json'))} \
        --bam ${gq(bam)} --deepvariant-root ${gq(params.deepvariant_root)} --examples-dir ${gq(examples)} \
        --threads ${task.cpus} --output-prefix ${gq(meta.sample + '.' + chrom)}
    """
}

process CALL_POSTPROCESS {
    tag { "${meta.sample}:${chrom}" }
    publishDir "${params.output_directory}/samples/${meta.sample}/calls/chromosomes", mode: 'copy', pattern: "${meta.sample}.${chrom}.*"
    input:
    tuple val(meta), val(chrom), path(bam), path(bai), path(reference_dir), path(benchmark_assets), path(examples), path(inference)
    path helper
    output:
    tuple val(meta), val(chrom), path("${meta.sample}.${chrom}.normalized.vcf.gz"), path("${meta.sample}.${chrom}.normalized.vcf.gz.tbi"), path(benchmark_assets), emit: calls
    path("${meta.sample}.${chrom}.calling.json"), emit: metrics
    script:
    """
    python ${gq(helper)} nuclear --stage postprocess --chrom ${gq(chrom)} --sample ${gq(meta.sample)} --sex ${gq(meta.sex)} \
        --reference ${gq(reference_dir.resolve('reference.fa'))} --reference-manifest ${gq(reference_dir.resolve('reference_manifest.json'))} \
        --bam ${gq(bam)} --deepvariant-root ${gq(params.deepvariant_root)} --examples-dir ${gq(examples)} \
        --inference-file ${gq(inference)} --threads ${task.cpus} --output-prefix ${gq(meta.sample + '.' + chrom)}
    """
}

process BAM_QC {
    tag { meta.sample }
    publishDir "${params.output_directory}", mode: 'copy', pattern: 'qc'
    input:
    tuple val(meta), path(bam), path(bai), path(stats), path(reference_dir), path(benchmark_assets)
    output:
    path('qc')
    script:
    def stats_args = gpaths(stats instanceof Collection ? stats : [stats])
    """
    mkdir -p qc
    samtools flagstat -@ ${Math.max(0, (task.cpus as int) - 1)} -O json ${gq(bam)} > qc/HG002.flagstat.json
    mosdepth --threads ${Math.max(0, (task.cpus as int) - 1)} --no-per-base --by 1000000 --thresholds 10,20 \
        --flag 3844 --mapq 20 qc/HG002.depth ${gq(bam)}
    cp ${stats_args} qc/
    python - ${gq(reference_dir.resolve('reference.fa.fai'))} <<'PY'
import csv
import json
from pathlib import Path
import sys
lengths = {}
with open(sys.argv[1]) as handle:
    for line in handle:
        fields = line.rstrip().split(chr(9))
        lengths[fields[0]] = int(fields[1])
autosomes = ['chr' + str(i) for i in range(1, 23)]
if any(chrom not in lengths for chrom in autosomes):
    raise ValueError('CHM13 reference lacks an expected autosome')
with open('qc/HG002.depth.mosdepth.summary.txt') as handle:
    rows = {row['chrom']: row for row in csv.DictReader(handle, delimiter=chr(9))}
denominator = sum(lengths[chrom] for chrom in autosomes)
depth_sum = sum(int(rows[chrom]['bases']) if chrom in rows else 0 for chrom in autosomes)
result = dict(sample='HG002', autosomal_reference_bases=denominator,
              autosomal_aligned_base_depth_sum=depth_sum,
              autosomal_mean_depth=depth_sum / denominator,
              excluded_sam_flags=3844, minimum_mapping_quality=20,
              overlapping_mates_counted_once=True, base_quality_filtered=False,
              denominator='All chr1-22 reference positions, including masked/N bases.',
              nominal_input_coverage='NIST public PCR-free NovaSeq 35x; actual mapped depth is reported above.')
Path('qc/coverage.json').write_text(json.dumps(result, indent=2) + chr(10))
PY
    """
}

process COMPARE {
    tag { chrom }
    publishDir "${params.output_directory}/comparisons", mode: 'copy'
    input:
    tuple val(meta), val(chrom), path(query), path(query_index), path(benchmark_assets)
    path helper
    path(features, stageAs: 'calibration_features.py')
    path reference_dir
    output:
    tuple val(chrom), path("compare_${chrom}")
    script:
    """
    python ${gq(helper)} compare --truth ${gq(benchmark_assets.resolve('truth.vcf.gz'))} \
        --bed ${gq(benchmark_assets.resolve('benchmark.bed'))} --query ${gq(query)} \
        --reference ${gq(reference_dir.resolve('reference.fa'))} \
        --reference-sdf ${gq(benchmark_assets.resolve('reference.sdf'))} --chrom ${gq(chrom)} \
        --sample ${gq(meta.sample)} --rtg ${gq(params.rtg)} --threads ${task.cpus} --output ${gq('compare_' + chrom)}
    """
}

process REPORT {
    publishDir "${params.output_directory}", mode: 'copy'
    input:
    path comparisons
    path qc
    path calling_metrics
    path pair_json
    path resources_json
    path(manifest, stageAs: 'assets.json')
    path helper
    path(features, stageAs: 'calibration_features.py')
    output:
    path('GIAB_HG002_benchmark_results.zip'), emit: archive
    path('report'), emit: report
    script:
    """
    python ${gq(helper)} report --inputs ${gpaths(comparisons)} --output report
    mkdir -p report/qc report/calling report/resources
    cp -a ${gq(qc)}/. report/qc/
    cp ${gpaths(calling_metrics)} report/calling/
    cp ${gq(pair_json)} report/resources/pair.json
    cp ${gq(resources_json)} report/resources/resources.json
    cp ${gq(manifest)} report/resources/assets.json
    python - ${gpaths(comparisons)} <<'PY'
from pathlib import Path
from zipfile import ZipFile, ZIP_DEFLATED
import sys
with ZipFile('GIAB_HG002_benchmark_results.zip', 'w', compression=ZIP_DEFLATED) as archive:
    for path in sorted(Path('report').rglob('*')):
        if path.is_file():
            archive.write(path, path.as_posix())
    for directory in map(Path, sys.argv[1:]):
        small_files = [directory / name for name in ('metrics.json', 'metrics.tsv', 'query_het_indel_gq.tsv', 'spanning_deletion_context.tsv', 'input_eligibility.json', 'rtg.version.txt', 'context_metrics.tsv', 'threshold_deltas.tsv', 'error_examples.json', 'complex_exclusions.bed', 'common_evaluation.bed', 'evaluation_scope.json', 'raw_metrics.tsv', 'raw_summary.json')]
        small_files += sorted(directory.rglob('*.command.log'))
        small_files += sorted(directory.rglob('summary.txt'))
        small_files += sorted(directory.rglob('vcfeval.log'))
        for path in small_files:
            if path.is_file():
                archive.write(path, 'chromosomes/' + directory.name + '/' + path.relative_to(directory).as_posix())
PY
    """
}

process DONOR_AUDIT {
    tag { "${donor.sample}:${donor.chrom}" }
    publishDir "${params.output_directory}/donor_audits/${donor.sample}", mode: 'copy'
    input:
    tuple val(donor), path(vcf, stageAs:'calls/*'), path(vcf_index, stageAs:'calls/*'),
        path(reference, stageAs:'reference/*'), path(reference_index, stageAs:'reference/*'),
        path(reference_manifest, stageAs:'reference/*'),
        path(panel, stageAs:'panel/*'), path(panel_index, stageAs:'panel/*'),
        path(panel_metadata, stageAs:'panel_metadata/*'), path(panel_accessibility, stageAs:'panel_accessibility/*'),
        path(read_phase, stageAs:'read_phase/*'), path(read_phase_index, stageAs:'read_phase/*'),
        path(population_phase, stageAs:'population_phase/*'), path(population_phase_index, stageAs:'population_phase/*')
    path helper
    path(features, stageAs:'calibration_features.py')
    output:
    tuple val("${donor.sample}"), val("${donor.chrom}"), path("donor_${donor.sample}_${donor.chrom}")
    script:
    def metadata_option = panel_metadata ? "--panel-metadata ${gq(panel_metadata)}" : ''
    def accessibility_option = panel_accessibility ? "--panel-accessibility ${gq(panel_accessibility)}" : ''
    def aliases = (donor.target_panel_aliases ?: []).collect { '--target-panel-alias ' + gq(it) }.join(' ')
    """
    python ${gq(helper)} --sample ${gq(donor.sample)} --species ${gq(donor.species)} --chrom ${gq(donor.chrom)} \
        --vcf ${gq(vcf)} --reference ${gq(reference)} --reference-manifest ${gq(reference_manifest)} \
        --panel ${gq(panel)} ${metadata_option} ${accessibility_option} ${aliases} \
        --read-phase ${gq(read_phase)} --population-phase ${gq(population_phase)} \
        --threads ${task.cpus} --output ${gq('donor_' + donor.sample + '_' + donor.chrom)}
    """
}

process BRIDGE_REPORT {
    publishDir "${params.output_directory}", mode:'copy'
    input:
    path giab_report
    path giab_archive
    path donor_inputs
    path quality_summary
    path helper
    path(features, stageAs:'calibration_features.py')
    path donor_plan
    output:
    path('WGS_calibration_results.zip')
    path('calibration')
    script:
    def quality_option = quality_summary ? "--quality-summary ${gq(quality_summary)}" : ''
    """
    python ${gq(helper)} --giab-report ${gq(giab_report)} --donor-inputs ${gpaths(donor_inputs)} \
        --output calibration ${quality_option}
    cp ${gq(donor_plan)} calibration/donor_plan.json
    python - ${gq(giab_archive)} ${gpaths(donor_inputs)} <<'PY'
from pathlib import Path
from zipfile import ZipFile, ZIP_DEFLATED
import sys
with ZipFile('WGS_calibration_results.zip', 'w', compression=ZIP_DEFLATED) as archive:
    original = Path(sys.argv[1])
    archive.write(original, original.name)
    for path in sorted(Path('calibration').rglob('*')):
        if path.is_file():
            archive.write(path, path.as_posix())
    for directory in map(Path, sys.argv[2:]):
        for path in sorted(directory.rglob('*')):
            if path.is_file():
                archive.write(path, 'donor_audits/' + directory.name + '/' + path.relative_to(directory).as_posix())
PY
    """
}

workflow {
    def manifest = file(params.assets_manifest, checkIfExists:true)
    def specification = new groovy.json.JsonSlurper().parseText(manifest.text)
    def requiredKeys = ['truth', 'bed', 'R1', 'R2']
    if (!specification.assets || requiredKeys.any { !specification.assets[it]?.name })
        error('GIAB asset manifest must contain named truth, bed, R1 and R2 assets')
    def resourceHelper = file(params.resources_helper, checkIfExists:true)
    def compareHelper = file(params.compare_helper, checkIfExists:true)
    def featuresHelper = file(params.features_helper, checkIfExists:true)
    def donorsHelper = file(params.donors_helper, checkIfExists:true)
    def bridgeHelper = file(params.bridge_helper, checkIfExists:true)
    def callHelper = file(params.call_helper, checkIfExists:true)
    def reference = file(params.reference_dir, checkIfExists:true)
    def donorPlan = file(params.donor_plan, checkIfExists:true)
    def donorRows = new groovy.json.JsonSlurper().parseText(donorPlan.text).donors
    if (!(donorRows instanceof List) || donorRows.size() != 45 ||
            donorRows.collect { it.sample + ':' + it.chrom }.toSet().size() != 45 ||
            donorRows.count { it.sample == 'H20961' && it.species == 'human' } != 22 ||
            donorRows.count { it.sample == 'C8861' && it.species == 'chimp' } != 23)
        error('Donor calibration requires unique autosomal inputs for H20961 (22) and C8861 (23)')
    def donorInputs = Channel.fromList(donorRows).map { donor ->
        def required = { value -> file(value, checkIfExists:true) }
        tuple(donor, required(donor.vcf), gindex(donor.vcf), required(donor.reference), required(donor.reference + '.fai'),
              required(donor.reference_manifest), required(donor.panel), gindex(donor.panel),
              donor.panel_metadata ? required(donor.panel_metadata) : [],
              donor.panel_accessibility ? required(donor.panel_accessibility) : [],
              required(donor.read_phase), gindex(donor.read_phase),
              required(donor.population_phase), gindex(donor.population_phase))
    }
    // Existing donor callsets are audited immediately, independently of public-read downloads.
    def donorAudits = DONOR_AUDIT(donorInputs, donorsHelper, featuresHelper)
    def orderedDonors = donorAudits.collect(flat:false).map { rows ->
        if (rows.size() != 45 || rows.collect { it[0] + ':' + it[1] }.toSet().size() != 45)
            error('Calibration report requires all 45 completed donor chromosome audits')
        rows.sort { a,b -> (a[0] + ':' + a[1]) <=> (b[0] + ':' + b[1]) }.collect { it[2] }
    }
    def qualitySummary = params.quality_summary ? Channel.value(file(params.quality_summary, checkIfExists:true)) : Channel.value([])
    def downloads = DOWNLOAD(Channel.fromList(requiredKeys.collect { key -> tuple(key, specification.assets[key]) }), manifest, resourceHelper)
    def truth = downloads.filter { key, path -> key == 'truth' }.map { key, path -> path }
    def bed = downloads.filter { key, path -> key == 'bed' }.map { key, path -> path }
    def prepared = PREPARE_TRUTH(truth.combine(bed), reference, manifest, resourceHelper)
    def r1 = downloads.filter { key, path -> key == 'R1' }.map { key, path -> path }
    def r2 = downloads.filter { key, path -> key == 'R2' }.map { key, path -> path }
    def pair = CHECK_PAIR(r1.combine(r2).combine(prepared), resourceHelper)
    def samples = pair.map { first, second, evidence, resources ->
        [sample:'HG002', species:'human', sex:'male', ref_id:'human', umi_mode:'none',
         lanes:[[id:'NIST_NovaSeq35x', library_id:'HG002_NIST_PCRfree',
                 rg_id:'HG002.NIST_NovaSeq35x', rg_pu:'NIST_NovaSeq35x',
                 r1:first.toString(), r2:second.toString()]]]
    }
    // Reference/index creation also waits for successful truth/pair preflight.
    def references = pair.map { first, second, evidence, resources -> tuple('human', reference) }
    def mapped = COHORT_MAPPING(samples, references).marked
    def ready = mapped.combine(prepared).map { meta, bam, bai, stats, resources -> tuple(meta,bam,bai,stats,reference,resources) }
    def inputs = ready.flatMap { meta, bam, bai, stats, ref, resources ->
        (1..22).collect { number -> tuple(meta,'chr' + number,bam,bai,ref,resources) }
    }
    def examples = CALL_EXAMPLES(inputs, callHelper)
    def inference = CALL_INFERENCE(examples, callHelper)
    def called = CALL_POSTPROCESS(inference, callHelper)
    def qc = BAM_QC(ready)
    def comparisons = COMPARE(called.calls, compareHelper, featuresHelper, reference)
    def orderedComparisons = comparisons.collect(flat:false).map { rows ->
        if (rows.size() != 22 || rows.collect { it[0] }.toSet() != (1..22).collect { 'chr' + it }.toSet())
            error('GIAB report requires one successful comparison for each autosome')
        rows.sort { a,b -> (a[0].substring(3) as int) <=> (b[0].substring(3) as int) }.collect { it[1] }
    }
    def benchmarkReport = REPORT(orderedComparisons, qc, called.metrics.collect().map { it.sort { a,b -> a.name <=> b.name } },
           pair.map { first, second, evidence, resources -> evidence },
           prepared.map { it.resolve('resources.json') }, manifest, compareHelper, featuresHelper)
    BRIDGE_REPORT(benchmarkReport.report, benchmarkReport.archive, orderedDonors, qualitySummary,
                  bridgeHelper, featuresHelper, donorPlan)
}
