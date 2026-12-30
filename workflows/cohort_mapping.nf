nextflow.enable.dsl=2

// Reuse the tested minimap2/fixmate/coordinate-sort and per-library duplicate
// marking implementations. The cohort layer supplies collision-safe lane IDs.
include {
    split_reads as SPLIT;
    align_dna_files as ALIGN;
    cat_dna_bams as MERGE_LIBRARY;
    dna_mkdup as MARKDUP
} from './align_dna.nf'

def cq(value) { "'" + value.toString().replace("'", "'\"'\"'") + "'" }
def mapping_list(value) { value instanceof Collection ? value : [value] }
def mapping_chunk(path) {
    def match = path.name =~ /\.(\d+)\.fastq\.gz$/
    if (!match.find()) error("Unexpected split FASTQ filename: ${path}")
    match.group(1) as int
}

process INDEX {
    tag { ref_id }
    publishDir "${params.output_directory}/references/${ref_id}", mode: 'copy', pattern: '*.mm2'
    input:
    tuple val(ref_id), path(refdir)
    output:
    tuple val(ref_id), path(refdir), path('reference.fa.mm2')
    script:
    """
    minimap2 -t ${Math.max(1, (task.cpus as int) - 1)} -x sr -I 8G \
        -d reference.fa.mm2 ${cq(refdir.toString() + '/reference.fa')}
    """
}

process MERGE_SAMPLE {
    tag { meta.sample }
    publishDir "${params.output_directory}/samples/${meta.sample}/mapping", mode: 'copy'
    input:
    tuple val(meta), path(bams), path(bais), path(stats)
    output:
    tuple val(meta), path("${meta.sample}.bam"), path("${meta.sample}.bam.bai"), path('markdup_stats/*.markdup.txt')
    script:
    def all_bams = mapping_list(bams)
    def all_bais = mapping_list(bais)
    def all_stats = mapping_list(stats)
    def bam_args = all_bams.collect { cq(it) }.join(' ')
    def stats_args = all_stats.collect { cq(it) }.join(' ')
    def target = meta.sample + '.bam'
    // All tasks use the same BeeGFS work filesystem. One library needs only a
    // new hard link to its immutable BAM; multiple libraries need a merge.
    def combine = all_bams.size() == 1
        ? "ln -L ${cq(all_bams[0])} ${cq(target)}\nln -L ${cq(all_bais[0])} ${cq(target + '.bai')}"
        : "samtools merge -c -@ ${Math.max(0, (task.cpus as int) - 1)} ${cq(target)} ${bam_args}\nsamtools index -@ ${Math.max(0, (task.cpus as int) - 1)} ${cq(target)}"
    """
    ${combine}
    samtools quickcheck -v ${cq(target)}
    mkdir -p markdup_stats
    cp ${stats_args} markdup_stats/
    """
}

workflow COHORT_MAPPING {
    take:
    samples
    references

    main:
    def indexed = INDEX(references)
    def library_meta = samples.flatMap { meta ->
        meta.lanes.collect { it.library_id }.unique().sort().withIndex().collect { lib, number ->
            tuple(meta.sample + '.LB' + (number + 1), meta)
        }
    }
    def lane_inputs = samples.flatMap { meta ->
        def libraries = meta.lanes.collect { it.library_id }.unique().sort()
        meta.lanes.collect { lane ->
            def unit = [library_key: meta.sample + '.LB' + (libraries.indexOf(lane.library_id) + 1),
                        expected_chunks: meta.lanes.count { it.library_id == lane.library_id } * (params.num_chunks as int),
                        ref_id: meta.ref_id,
                        rg: "@RG\\tID:${lane.rg_id}\\tSM:${meta.sample}\\tLB:${lane.library_id}\\tPL:ILLUMINA\\tPU:${lane.rg_pu}"]
            tuple(unit, meta.sample + '__' + lane.id,
                  file(lane.r1, checkIfExists: true), file(lane.r2, checkIfExists: true))
        }
    }
    def split_pairs = SPLIT(lane_inputs).flatMap { unit, basename, first_files, second_files ->
        def first = mapping_list(first_files).collectEntries { [(mapping_chunk(it)): it] }
        def second = mapping_list(second_files).collectEntries { [(mapping_chunk(it)): it] }
        if (first.keySet() != second.keySet() || first.size() != (params.num_chunks as int))
            error("Incomplete/unmatched split FASTQs for ${basename}")
        first.keySet().sort().collect { number ->
            tuple(unit.ref_id, unit, basename, unit.rg, number, first[number], second[number])
        }
    }
    def align_inputs = split_pairs.combine(indexed, by: 0).map { ref_id, unit, basename, rg, number, r1, r2, refdir, index ->
        tuple(unit, basename, rg, number, r1, r2, refdir.resolve('reference.fa'), index)
    }
    def library_chunks = ALIGN(align_inputs)
        .map { unit, bam, bai -> tuple(groupKey(unit.library_key, unit.expected_chunks), bam, bai) }
        .groupTuple()
        .map { library_group, bams, bais ->
            def library = library_group.getGroupTarget()
            def ordered = mapping_list(bams).sort { it.name }
            def by_name = mapping_list(bais).collectEntries { [(it.name): it] }
            def indexes = ordered.collect { bam ->
                if (!by_name[bam.name + '.bai']) error("Missing BAM index for ${bam}")
                by_name[bam.name + '.bai']
            }
            tuple(library, ordered, indexes)
        }
    def marked_libraries = MARKDUP(MERGE_LIBRARY(library_chunks))
        .join(library_meta, by: 0)
        .map { library, bam, bai, stats, meta ->
            tuple(groupKey(meta, meta.lanes.collect { it.library_id }.unique().size()), bam, bai, stats)
        }
        .groupTuple()
        .map { sample_group, bams, bais, stats ->
            // Scheduler completion order must not change the sample merge's
            // task identity or associate an index with the wrong library.
            def ordered = mapping_list(bams).sort { it.name }
            def by_name = mapping_list(bais).collectEntries { [(it.name): it] }
            def indexes = ordered.collect { bam ->
                if (!by_name[bam.name + '.bai']) error("Missing marked-library index for ${bam}")
                by_name[bam.name + '.bai']
            }
            tuple(sample_group.getGroupTarget(), ordered, indexes, mapping_list(stats).sort { it.name })
        }
    def completed = MERGE_SAMPLE(marked_libraries)

    emit:
    marked = completed
}
