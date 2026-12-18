// Runs depth-dependent analyses on aligned, duplicate-marked BAMs.
//
// Example:
//   nextflow run depth_dependent.nf --genome T2T_chm13v2.0+meth_controls --bam_files 'bams/*.bam'

include { check_library_depth; depth_dependent_analysis } from './subworkflows/depth_dependent_analysis.nf'
include { feature_coverage_layout }             from './modules/depth_dependent'
include { methylDackel_extract }               from './modules/methyldackel_extract'
include { hasContigGroups }                    from './lib/contig_groups.nf'
// Feature coverage publishes here (modules/feature_coverage.nf). This is set before the
// include because a module sees only the params that exist when it is included.
params.feature_cov_output_dir = "${params.outputDir}/feature_coverage"
include { feature_coverage }                   from './subworkflows/feature_coverage.nf'

// Glob of aligned, duplicate-marked, indexed BAMs (<name>.bam.bai or <name>.bai). Library
// names come from the BAM name with trailing lowercase dot-tags removed
// (1ng_x_1.ds.md.bam -> 1ng_x_1).
params.bam_files = null
// Glob of <library>_CpG.methylKit.gz files. Library names must match the BAM names.
params.mk_files = null
// Optional output directory of feature_cov_meth.nf for the same libraries. Its feature
// coverage and depth plots are added to the report, and feature coverage does not run here.
params.feature_cov_dir = null

workflow {
    if (!nextflow.version.matches('>=25.04')) {
        error "This pipeline requires Nextflow >=25.04. Found: ${nextflow.version}."
    }

    if (!params.genome || !params.genomes.containsKey(params.genome)) {
        error "Set --genome to one of: ${params.genomes.keySet().join(', ')}"
    }
    if (!params.bam_files && !params.mk_files) {
        error "Set --bam_files (aligned BAMs), --mk_files (CpG methylKit files), or both."
    }
    def reference_list = params.genomes[params.genome]
    def contig_groups = hasContigGroups(reference_list) ? file("${reference_list.gc_groups_dir}/contig_groups.tsv") : []
    def genome_fa = channel.value(reference_list.genome_fa)

    bams = params.bam_files
        ? channel.fromPath(params.bam_files, checkIfExists: true).map { bam ->
              def candidates = [file("${bam}.bai"), file(bam.toString().replaceFirst(/\.bam$/, '.bai'))]
              def bai = candidates.find { f -> f.exists() }
              if (!bai) {
                  error "No index for ${bam}: expected ${candidates.join(' or ')}"
              }
              tuple(bam.name.replaceFirst(/(\.[a-z]+)*\.bam$/, ''), bam, bai)
          }
        : channel.empty()

    if (params.bam_files) {
        check_library_depth( bams, contig_groups )
        ready = check_library_depth.out.ready
        depth_check = check_library_depth.out.table
    } else {
        ready = channel.value(true)
        depth_check = []
    }

    if (params.mk_files) {
        methylkits = channel.fromPath(params.mk_files, checkIfExists: true)
            .map { f -> tuple(f.name.replaceFirst(/_CpG\.methylKit(\.gz)?$/, ''), f) }
    } else {
        // Extract only once enough libraries pass the depth check, so shallow sets cost one mosdepth pass each.
        ready_bams = bams.combine(ready.filter { is_ready -> is_ready })
            .map { library, bam, bai, _ready -> tuple(library, bam, bai) }
        methylDackel_extract( ready_bams, genome_fa, channel.value(reference_list.genome_fai), 'cpg' )
        methylkits = methylDackel_extract.out.cpg
    }

    // Feature coverage needs the BAMs and the genome's feature annotations.
    def annotations = reference_list.feature_annotations
    if (params.feature_cov_dir) {
        feature_files = ['combined_feature_counts.tsv', 'feature_cov_meth_summary.tsv'].collect { f ->
            file("${params.feature_cov_dir}/${f}", checkIfExists: true) }
    } else if (params.skip_feature_coverage || !params.bam_files || !annotations) {
        if (!params.skip_feature_coverage && params.bam_files) {
            log.info "Feature coverage: no feature_annotations for genome ${params.genome}; the report has no feature tabs."
        }
        feature_files = []
    } else {
        feature_coverage_layout(
            bams.combine(ready.filter { is_ready -> is_ready })
                .map { library, bam, _bai, _ready -> tuple(library, bam) }
        )
        feature_ready = feature_coverage_layout.out.collect(flat: false).map { layouts ->
            def unsupported = layouts.findAll { library, layout ->
                def counts = layout.readLines().collect { it as long }
                counts[0] == 0 || counts[1] > 0
            }.collect { library, _layout -> library }
            if (unsupported) {
                log.warn "Feature coverage skipped: paired-end reads are required; single-end, mixed-layout or empty BAMs: ${unsupported.join(', ')}."
            }
            !unsupported
        }
        feature_coverage(
            bams.map { library, bam, bai -> tuple(library, [bam, bai]) },
            // The context is CpG, the only one depth_dependent.nf extracts.
            methylkits.combine(ready.filter { is_ready -> is_ready })
                .map { library, mk, _ready -> tuple(library, 'CpG', mk) },
            annotations,
            channel.value(file(reference_list.genome_fai, checkIfExists: true)),
            feature_ready
        )
        feature_files = feature_coverage.out.combined_counts.concat(feature_coverage.out.summary).collect().ifEmpty([])
    }

    depth_dependent_analysis(
        methylkits,
        genome_fa,
        contig_groups,
        feature_files,
        bams,
        ready,
        depth_check
    )
}
