#! /usr/bin/env nextflow
import java.util.zip.GZIPInputStream
import java.nio.file.Files

// An explicit ATAC->output-library map may rename or subset source libraries.
// Without one, rg_metadata.library is the authoritative library assignment.
def atac_map = [:]
if (!params.demux_species && params.atac_map){
    new File(params.atac_map).eachLine { line, number ->
        if (!line.trim()) return
        def fields = line.split('\t', -1)
        if (fields.length != 2 || !fields[0].trim() || !fields[1].trim()){
            error("Malformed atac_map row " + number + ": expected two nonempty tab-separated names")
        }
        def source = fields[0].trim()
        if (atac_map.containsKey(source)){
            error("Duplicate ATAC source-library key in atac_map: " + source)
        }
        atac_map[source] = fields[1].trim()
    }
}

def atac_ref_map = [:]
if (params.atac_ref_species){
    new File(params.atac_ref_species).eachLine { line ->
        def (species, ref) = line.split('\t')
        atac_ref_map[species] = ref
    }
}

// Keep the library assignment as well as the read-group line. Filename parsing
// must not override a source unit already assigned by the staging manifest.
def rg_meta = [:]
def rg_sources = [:]
if (params.rg_metadata){
    def first = true
    new File(params.rg_metadata).eachLine { line, number ->
        if (first){
            first = false
            def header = line.split('\t', -1)
            def expected = ['fnbase', 'library', 'bp_id', 'sample_idx', 'lane',
                            'flowcell', 'lane_num', 'pu', 'rg_id', 'rg_string']
            if (header.toList() != expected){
                error("Unrecognized rg_metadata columns; expected: " + expected.join('\t'))
            }
            return
        }
        if (!line.trim()) return
        def fields = line.split('\t', -1)
        if (fields.length != 10 || !fields[0] || !fields[1] || !fields[8] || !fields[9]){
            error("Malformed rg_metadata row " + number + ": source key, library and read group are required")
        }
        def key = fields[0]
        if (rg_sources.containsKey(key)){
            error("Duplicate ATAC source-unit key in rg_metadata: " + key)
        }
        def rg_fields = fields[9].replace('\\t', '\t').split('\t')
        def rg_ids = rg_fields.findAll{ it.startsWith('ID:') }.collect{ it.substring(3) }
        def rg_samples = rg_fields.findAll{ it.startsWith('SM:') }.collect{ it.substring(3) }
        if (rg_fields[0] != '@RG' || rg_ids != [fields[8]] || rg_samples != [fields[1]]){
            error("Read-group ID or sample disagrees with rg_metadata for source unit: " + key)
        }
        rg_meta[key] = fields[9]
        rg_sources[key] = [library: fields[1], rg_id: fields[8]]
    }
    if (first || rg_sources.isEmpty()){
        error("rg_metadata contains no source units")
    }
}

/**
 * Strip optional __RunTag from a filename component before extracting
 * the library name. Upstream consolidation appends the run tag as
 * __Run001 between _S##_L## and _R#_.
 *
 * After removing the read token and FASTQ suffix:
 *   Tet_2025_Multiome-ATAC_3_S3_L002__Run001 -> Tet_2025_Multiome-ATAC_3_S3_L002
 *   Tet_2025_Multiome-ATAC_3_S3_L002         -> Tet_2025_Multiome-ATAC_3_S3_L002
 *
 * fnbase keeps the full name (with run tag) as the exact metadata key.
 */
def strip_run_tag(s){
    return s.replaceFirst(/__Run\d+$/, '')
}

/** Canonicalize legacy and bcl-convert names with trailing _L# annotations. */
def canonical_library_name(s){
    def before_sample = strip_run_tag(s).replaceFirst(/_S\d+_L\d+$/, '')
    return before_sample.replaceFirst(/(?:_L\d+)+$/, '')
}

// Resolve and fingerprint each used helper once per run. Its task input makes
// resume sensitive to executable changes without hashing sequencing data.
@groovy.transform.Memoized
def atac_helper(name){
    def candidates = [projectDir.resolve('bin').resolve(name), projectDir.resolve(name)]
    candidates.addAll((System.getenv('PATH') ?: '').split(File.pathSeparator).collect{
        new File(it, name).toPath().toAbsolutePath()
    })
    for (def candidate : candidates){
        if (Files.isRegularFile(candidate) && Files.isExecutable(candidate)){
            def executable = candidate.toRealPath()
            def digest = java.security.MessageDigest.getInstance('SHA-256')
            Files.newInputStream(executable).withCloseable { stream ->
                byte[] buffer = new byte[65536]
                int count
                while ((count = stream.read(buffer)) != -1){
                    digest.update(buffer, 0, count)
                }
            }
            return [executable.toString(), digest.digest().encodeHex().toString()]
        }
    }
    error("Required ATAC helper is not executable: " + name)
}

process preproc_atac_files{
    time '168h'
    cpus 1
    memory '32 GB'
    
    input:
    tuple val(lib),
    val(basename),
    file(r1),
    file(r2),
    file(r3),
    file(idx),
    val(num_chunks),
    val(helper),
    file(wl)
    
    output:
    tuple val(lib),
    val(basename),
    file("preproc/*_R1*.{fastq,fq}.gz"),
    file("preproc/*_R2*.{fastq,fq}.gz"),
    file(idx)

    script:
    """
    mkdir preproc
    echo "${helper[1]}  ${helper[0]}" | sha256sum --check
    "${helper[0]}" -1 ${r1} -2 ${r2} -3 ${r3} -o preproc -w ${wl} ${num_chunks ? '-n ' + num_chunks : ''}
    """
}
process preproc_atac_files_multiome{
    time '168h'
    cpus 1
    memory '32 GB'
    
    input:
    tuple val(lib),
    val(basename),
    file(r1),
    file(r2),
    file(r3),
    file(idx),
    val(num_chunks),
    val(helper),
    file(wl_rna),
    file(wl_atac)
    
    output:
    tuple val(lib),
    val(basename),
    file("preproc/*_R1*.{fastq,fq}.gz"),
    file("preproc/*_R2*.{fastq,fq}.gz"),
    file(idx)

    script:
    """
    mkdir preproc
    echo "${helper[1]}  ${helper[0]}" | sha256sum --check
    "${helper[0]}" -1 ${r1} -2 ${r2} -3 ${r3} -o preproc -w ${wl_rna} -W ${wl_atac} ${num_chunks ? '-n ' + num_chunks : ''}
    """
}

process align_atac_files{
    time { 168.hour * Math.min(task.attempt, 2) }
    cpus ((params.threads as int) + 4)
    memory params.memgb + ' GB'
    errorStrategy { task.exitStatus in 137..140 ? 'retry' : 'terminate' }
    maxRetries 3
    
    input:
    tuple val(lib),
    val(basename),
    val(rg_string),
    val(num),
    file(idx),
    file(r1),
    file(r2)
    
    output:
    tuple val(lib), file("${basename}_${num}_sorted.bam")

    script:
    // Budget the mapper's extra I/O thread, fixmate and both sort main threads.
    def sort_threads = Math.max(0, ((task.cpus - (params.threads as int) - 4) / 2) as int)
    def sort_memory = Math.max(1, (task.memory.toMega() * 0.60 / (2 * (sort_threads + 1))) as long)
    """
    set -o pipefail
    minimap2 -t ${params.threads} -y -a -x sr -R "${rg_string}" ${idx} ${r1} ${r2} \
| samtools sort -n -u -@ ${sort_threads} -m ${sort_memory}M - \
| samtools fixmate -m -u - - \
| samtools sort -@ ${sort_threads} -m ${sort_memory}M -o ${basename}_${num}_sorted.bam
    """    
   
}

process cat_atac_bams{
    time { 168.hour * Math.min(task.attempt, 2) }
    cpus params.threads
    memory params.memgb + ' GB'
    errorStrategy { task.exitStatus in 137..140 ? 'retry' : 'terminate' }
    maxRetries 3
    
    input:
    tuple val(lib),
    file(bams)
    
    output:
    tuple val(lib), file("atac_merged.bam")

    script:
    """
    samtools merge -@ ${Math.max(0, (task.cpus as int) - 1)} atac_merged.bam ${bams}
    """
}

process atac_mkdup{
    time '168h'
    cpus params.threads
    memory params.memgb + ' GB'
    
    input:
    tuple val(lib),
    file(bam)
    
    output:
    tuple val(lib),
    file("atac.bam"),
    file("atac.bam.bai")

    script:
    """
    samtools markdup -@ ${Math.max(0, (task.cpus as int) - 1)} -m t --barcode-tag CB ${bam} atac.bam
    samtools index atac.bam    
    """
}

process atac_namesort{
    time '168h'
    cpus params.threads
    memory params.memgb + ' GB'

    input:
    tuple val(lib),
    file(bam),
    file(bai)
    
    output:
    tuple val(lib),
    file("atac.bam"),
    file("atac.bam.bai"),
    file("atac_namesort.bam")

    script:
    def sort_threads = Math.max(0, (task.cpus as int) - 1)
    def sort_memory = Math.max(1, (task.memory.toMega() * 0.75 / (sort_threads + 1)) as long)
    """
    samtools sort -@ ${sort_threads} -m ${sort_memory}M -n -o atac_namesort.bam ${bam}
    """
}

process atac_fragments{
    time { 168.hour * Math.min(task.attempt, 2) }
    cpus params.threads
    memory params.memgb + ' GB'
    
    errorStrategy { task.exitStatus in 137..140 ? 'retry' : 'terminate' }
    maxRetries 3
    
    input:
    tuple val(lib),
    file(bam),
    file(bai)
    
    output:
    tuple val(lib),
    file("atac_fragments.tsv.gz"),
    file("atac_fragments.tsv.gz.tbi")

    script:
    def bgzip_threads = Math.max(1, ((task.cpus as int) / 2) as int)
    def sort_threads = Math.max(1, (task.cpus as int) - bgzip_threads - 1)
    def sort_memory = Math.max(1, (task.memory.toMega() * 0.50) as long)
    """
    set -o pipefail
    mkdir -p sinto_tmp
    TMPDIR="\$PWD/sinto_tmp" sinto fragments -p ${params.threads} --collapse_within -m 30 -t CB \
--use_chrom "." -b ${bam} -f atac_fragments.tsv
    rm -r sinto_tmp
    sort -T . --parallel=${sort_threads} -S ${sort_memory}M -k1,1V -k2,2n -k3,3n atac_fragments.tsv \
| bgzip -@ ${bgzip_threads} > atac_fragments.tsv.gz
    tabix -p bed atac_fragments.tsv.gz
    """
}

// Publication has its own cheap retry boundary. Completed mapping tasks remain
// cached; a resume only copies files whose source or destination has changed.
process atac_publish{
    cache false
    cpus 1
    memory '1 GB'
    time '168h'

    input:
    tuple val(lib), path(bam), path(bai), path(bam_namesort), path(fragments), path(fragment_index)

    output:
    tuple val(lib), path('atac_publish.complete')

    script:
    def destination = groovy.json.JsonOutput.toJson(file("${params.output_directory}/${lib}").toAbsolutePath().toString())
    """
    python3 - <<'PY'
import json
import os
import shutil
import subprocess
import tempfile
from pathlib import Path

destination = Path(${destination})
destination.mkdir(parents=True, exist_ok=True)
receipt = destination / '.atac_publish.json'
try:
    saved = json.loads(receipt.read_text())
except (OSError, ValueError):
    saved = {}
if not isinstance(saved, dict):
    saved = {}

def identity(path):
    stat = path.stat()
    return [str(path.resolve()), stat.st_dev, stat.st_ino, stat.st_size,
            stat.st_mtime_ns, stat.st_ctime_ns]

def write_receipt():
    fd, temporary = tempfile.mkstemp(prefix='.atac_publish.', dir=destination)
    try:
        with os.fdopen(fd, 'w') as handle:
            json.dump(saved, handle)
        os.replace(temporary, receipt)
    finally:
        Path(temporary).unlink(missing_ok=True)

for name in ('atac.bam', 'atac.bam.bai', 'atac_namesort.bam',
             'atac_fragments.tsv.gz', 'atac_fragments.tsv.gz.tbi'):
    source = Path(name)
    target = destination / name
    source_id = identity(source)
    prior = saved.get(name, {})
    if (target.is_file() and prior.get('source') == source_id
            and prior.get('destination') == identity(target)):
        continue
    if source.stat().st_size == 0:
        raise RuntimeError('Empty ATAC output: ' + name)
    if name.endswith('.bam'):
        subprocess.run(['samtools', 'quickcheck', '-v', str(source)], check=True)
    # Reuse this destination's partial path so a killed copy cannot leave a
    # second multi-terabyte temporary file behind on the next attempt.
    temporary = destination / ('.' + name + '.partial')
    temporary.unlink(missing_ok=True)
    try:
        shutil.copyfile(source, temporary)
        if Path(temporary).stat().st_size != source_id[3] or identity(source) != source_id:
            raise RuntimeError('ATAC output changed or copy was incomplete: ' + name)
        if name.endswith('.bam'):
            subprocess.run(['samtools', 'quickcheck', '-v', temporary], check=True)
        os.replace(temporary, target)
        saved[name] = {'source': source_id, 'destination': identity(target)}
        write_receipt()
    finally:
        Path(temporary).unlink(missing_ok=True)

subprocess.run(['samtools', 'quickcheck', '-v', str(destination / 'atac.bam'),
                str(destination / 'atac_namesort.bam')], check=True)
subprocess.run(['tabix', '-l', str(destination / 'atac_fragments.tsv.gz')],
               check=True, stdout=subprocess.DEVNULL)
Path('atac_publish.complete').write_text(str(destination))
PY
    """
}

/**
 * Checks the first line of a gzipped FASTQ file to see if a cell barcode tag
 * has been appended.
 */
def peek_check_bc(filePath){
    def line = ""
    Files.newInputStream(filePath).withCloseable { stream ->
        new GZIPInputStream(stream).withReader { reader ->
            line = new BufferedReader(reader).readLine()        
        }
    }
    def lnsplit = (line ?: '').split(' ')
    if ( lnsplit[-1] ==~ /^CB:Z:[ACGT]+$/){
        return true
    }
    else{
        return false
    }
}

// Return biological roles: basename, genomic mate 1, barcode, genomic mate 2.
// A null barcode denotes an already-preprocessed CB-tagged genomic pair.
def atac_source_descriptor(r1){
    def matcher = (r1.getFileName().toString() =~ /^(.+)_R1(_\d+)?\.(fastq|fq)(\.gz)?$/)
    if (!matcher.matches()){
        error("Unrecognized ATAC R1 filename: " + r1)
    }
    def match = matcher[0]
    def stem = match[1]
    // Keep historical metadata keys for _001; distinguish later source chunks.
    def fnbase = stem + (match[2] && match[2] != '_001' ? '__Part' + match[2].substring(1) : '')
    def suffix = (match[2] ?: '') + '.' + match[3] + (match[4] ?: '')
    return [fnbase, stem, suffix]
}

def atac_fastq_set(r1){
    def (fnbase, stem, suffix) = atac_source_descriptor(r1)
    def r2 = r1.resolveSibling(stem + '_R2' + suffix)
    def r3 = r1.resolveSibling(stem + '_R3' + suffix)
    def i2 = r1.resolveSibling(stem + '_I2' + suffix)
    if (!Files.exists(r2)){
        error("Missing ATAC R2 companion for " + r1)
    }
    if (Files.exists(r3) && Files.exists(i2)){
        error("Ambiguous ATAC read layout (both R3 and I2): " + r1)
    }
    if (Files.exists(r3)){
        return [fnbase, r1, r2, r3]
    }
    if (Files.exists(i2)){
        return [fnbase, r1, i2, r2]
    }
    if (peek_check_bc(r1) && peek_check_bc(r2)){
        return [fnbase, r1, null, r2]
    }
    error("Raw ATAC reads require a barcode companion (R2/R3 or I2/R2): " + r1)
}

// Resolve the entire finite source inventory before emitting the first task.
// Every requested metadata key must occur once. Known sources outside the
// requested library subset (or outside an explicit atac_map) are counted as
// deliberate exclusions; an unknown filename is never silently discarded.
def checked_atac_inputs(requested_values, paths, source_meta, library_map, explicit_map){
    def requested = []
    requested_values.each { value ->
        // Accept a singleton tuple as well as the ordinary library-name channel.
        if (value instanceof List && value.size() == 1) value = value[0]
        if (!(value instanceof CharSequence) || !value.toString().trim()){
            error("ATAC library channel must contain nonempty library names: " + value)
        }
        def name = value.toString().trim()
        if (requested.contains(name)){
            error("Duplicate requested ATAC library: " + name)
        }
        requested.add(name)
    }
    if (requested.isEmpty()) error("No ATAC libraries were requested")
    def requested_set = requested.toSet()
    def destinations = [:]
    source_meta.each { key, row ->
        destinations[key] = explicit_map ? library_map[row.library] : row.library
    }
    def expected = destinations.findAll{ key, destination -> requested_set.contains(destination) }.keySet().toSet()
    requested.each { name ->
        if (!destinations.values().contains(name)){
            error("Requested library has no selected source metadata: " + name)
        }
    }
    def seen_keys = [] as Set
    def seen_real_r1 = [:]
    def seen_selected = [] as Set
    def selected = []
    def excluded_library = 0
    def excluded_map = 0
    paths.sort{ it.toString() }.each { r1 ->
        def key = atac_source_descriptor(r1)[0]
        if (!seen_keys.add(key)){
            error("Multiple staged R1 files have the same source-unit key: " + key)
        }
        if (!source_meta.containsKey(key)){
            error("Staged ATAC input has no source metadata; explicit accounting is required: " + r1)
        }
        def destination = destinations[key]
        if (destination == null){
            // An explicit mapping file is a source-library selection as well as
            // a rename map. Such exclusions must not arise from filename parsing.
            excluded_map++
        } else if (!requested_set.contains(destination)){
            excluded_library++
        } else {
            if (!Files.isRegularFile(r1)) error("Selected ATAC R1 is unavailable: " + r1)
            def real_r1 = r1.toRealPath().toString()
            if (seen_real_r1.containsKey(real_r1)){
                error("Selected ATAC source is staged more than once: " + real_r1 +
                      " (" + seen_real_r1[real_r1] + ", " + key + ")")
            }
            seen_real_r1[real_r1] = key
            def roles = atac_fastq_set(r1)
            def physical_roles = roles[1..3].findAll{ it != null }.collect { role ->
                if (!Files.isRegularFile(role)) error("Selected ATAC read role is unavailable: " + role)
                role.toRealPath().toString()
            }
            if (physical_roles.toSet().size() != physical_roles.size()){
                error("One file is assigned to multiple biological read roles for source: " + key)
            }
            selected.add([destination] + roles)
            seen_selected.add(key)
        }
    }
    def missing = expected - seen_selected
    if (!missing.isEmpty()){
        error("Selected ATAC source units are absent from mapping_input: " + missing.sort().join(', '))
    }
    if (selected.size() != expected.size()){
        error("ATAC source accounting failed: expected " + expected.size() + ", routed " + selected.size())
    }
    return [inputs: selected, expected: expected.size(), excluded_library: excluded_library,
            excluded_map: excluded_map, libraries: requested.size()]
}

workflow align_atac_demux_species{
    main:
    
    if (!params.atac_ref_species){
        error("ATAC reference is required")
    }
    if (!params.demux_species){
        error("demux_species output dir is required")
    }
    if (!params.rg_metadata){
        error("rg_metadata is required; source FASTQ provenance may not be omitted")
    }
    
    def atac_sets = Channel.fromPath("${params.demux_species}/*/*/ATAC*_R1*.{fastq,fq}.gz").map{ fn ->
        def libn = fn.getParent().getParent().getFileName().toString()
        def species = fn.getParent().getFileName().toString()
        if (!atac_ref_map[species]){
            error("Species " + species + " does not have an ATAC reference specified")
        }
        [libn + "/" + species] + atac_fastq_set(fn) + [file(atac_ref_map[species])]
    }
    def atac_triples = atac_sets.filter{ lib, fnbase, r1, barcode, mate2, idx -> barcode != null }
        .map{ tup -> tup + [0, atac_helper('atac_fq_preprocess')] }
    
    if (params.multiome){
        if (!params.rna_whitelist || !params.atac_whitelist){
            error("Both rna_whitelist and atac_whitelist are required if multiome data")
        }
        def wl_rna = Channel.fromPath(params.rna_whitelist)
        def wl_atac = Channel.fromPath(params.atac_whitelist)
        atac_preproc1 = preproc_atac_files_multiome(atac_triples.combine(wl_rna).combine(wl_atac))
    }
    else{
        if (!params.atac_whitelist){
            error("ATAC whitelist required")
        }
        def wl = Channel.fromPath(params.atac_whitelist)
        atac_preproc1 = preproc_atac_files(atac_triples.combine(wl))
    } 

    def atac_pairs = atac_sets.filter{ lib, fnbase, r1, barcode, mate2, idx -> barcode == null }
        .map{ lib, fnbase, r1, barcode, mate2, idx -> [lib, fnbase, r1, mate2, idx] }
    
    atac_bams = atac_preproc1.concat(atac_pairs).map{ tup ->
        def lib = tup[0]
        def fsub = tup[1]
        if (!rg_meta.containsKey(fsub)){
            error("Missing ATAC read-group metadata for input unit: " + fsub)
        }
        def rg = rg_meta[fsub]
        [lib, fsub, rg, 0, tup[-1], tup[2], tup[3]]
    } | align_atac_files
    
    // Keep equal-quality singleton duplicate choices independent of job timing.
    atac_merged = cat_atac_bams(atac_bams.groupTuple().map{ lib, bams ->
        [lib, bams.sort{ it.getFileName().toString() }]
    })
    atac_marked = atac_mkdup(atac_merged)
    atac_name_sorted = atac_namesort(atac_marked)
    atac_fragment_files = atac_fragments(atac_marked)
    atac_publish(atac_name_sorted.join(atac_fragment_files))
}

process split_reads_atac{
    time '168h'
    cpus 1
    memory '32 GB'

    input:
    tuple val(libname), val(fnbase), path(r1), path(r2), path(idx), val(helper)

    output:
    tuple val(libname),
    val(fnbase),
    path(idx),
    path("*_R1*.fastq.gz"),
    path("*_R2*.fastq.gz")

    script:
    """
    echo "${helper[1]}  ${helper[0]}" | sha256sum --check
    "${helper[0]}" -1 ${r1} -2 ${r2} -o . -n ${params.num_chunks}
    """
}

workflow align_atac{
    take:
    libs
    
    main:
    
    if (!params.atac_ref){
        error("ATAC reference is required")
    }
    if (!params.atac_dir){
        error("ATAC reads directory is required")
    }
    if (!params.rg_metadata){
        error("rg_metadata is required; source FASTQ provenance may not be omitted")
    }
    if (params.num_chunks < 2){
        error("num_chunks must be at least 2")
    }

    def idx_atac = Channel.fromPath(params.atac_ref)
    
    // toList emits even an empty inventory, so missing inputs cannot bypass the
    // checks. Map wrappers keep combine from flattening the two inventory lists.
    def requested_batch = libs.toList().map{ names -> [requested: names] }
    def source_batch = Channel.fromPath("${params.atac_dir}/*_R1*.{fastq,fq}.gz")
        .toList().map{ paths -> [paths: paths] }
    def atac_sets = requested_batch.combine(source_batch).flatMap{ names, sources ->
        def accounted
        try {
            accounted = checked_atac_inputs(names.requested, sources.paths, rg_sources,
                                            atac_map, params.atac_map ? true : false)
        } catch (Exception failure){
            // DSL2 helper calls wrap errors; show the actual input problem on
            // the console instead of only an InvocationTargetException.
            while (failure instanceof java.lang.reflect.InvocationTargetException && failure.cause){
                failure = failure.cause
            }
            error("ATAC source accounting failed: " + failure.message)
        }
        log.info("ATAC source accounting: " + accounted.expected + " inputs for " +
                 accounted.libraries + " libraries; excluded by library subset=" +
                 accounted.excluded_library + ", by explicit atac_map=" + accounted.excluded_map)
        accounted.inputs
    }
    def atac_triples = atac_sets.filter{ lib, fnbase, r1, barcode, mate2 -> barcode != null }
    
    if (params.multiome){
        if (!params.atac_whitelist || !params.rna_whitelist){
            error("rna_whitelist and atac_whitelist are required for multiome data.")
        }
        def wl_rna = Channel.fromPath(params.rna_whitelist)
        def wl_atac = Channel.fromPath(params.atac_whitelist)    
        atac_preproc1 = preproc_atac_files_multiome(
            atac_triples.combine(idx_atac).map{ tup -> tup + [params.num_chunks, atac_helper('atac_fq_preprocess')] }.combine(wl_rna).combine(wl_atac))
    }
    else{
        if (!params.atac_whitelist){
            error("atac_whitelist is required")
        }
        def wl = Channel.fromPath(params.atac_whitelist)
        atac_preproc1 = preproc_atac_files(
            atac_triples.combine(idx_atac).map{ tup -> tup + [params.num_chunks, atac_helper('atac_fq_preprocess')] }.combine(wl))
    } 
    
    def atac_pairs = atac_sets.filter{ lib, fnbase, r1, barcode, mate2 -> barcode == null }
        .map{ lib, fnbase, r1, barcode, mate2 -> [lib, fnbase, r1, mate2] }
    atac_preproc2 = split_reads_atac(atac_pairs.combine(idx_atac).map{ tup -> tup + [atac_helper('split_read_files')] })
    
    atac_bams = atac_preproc1.map{ ln, fnbase, r1, r2, idx -> [ln, fnbase, idx, r1, r2] }
        .concat(atac_preproc2).flatMap{
        ln, fsub, idx, files1, files2 ->
            if (!rg_meta.containsKey(fsub)){
                error("Missing ATAC read-group metadata for input unit: " + fsub)
            }
            def rg = rg_meta[fsub]
            files2.indices.collect{ i -> [ln, fsub, rg, i, idx, files1[i], files2[i]] }
    } | align_atac_files

    // Keep equal-quality singleton duplicate choices independent of job timing.
    atac_merged = cat_atac_bams(atac_bams.groupTuple().map{ lib, bams ->
        [lib, bams.sort{ it.getFileName().toString() }]
    })
    atac_marked = atac_mkdup(atac_merged)
    atac_name_sorted = atac_namesort(atac_marked)
    atac_fragment_files = atac_fragments(atac_marked)
    atac_publish(atac_name_sorted.join(atac_fragment_files))

}
