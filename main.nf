include { registerEmailNotifications }                        from './lib/notifications.nf'
include { workflowContentHash; writeWorkflowContentManifest }  from './lib/workflow_content_hash.nf'
include { createVersionsFile }                                from './lib/versions.nf'
include { format_ngs_agg_opts }                               from './modules/aggregate_results'
include { mergeFastpJson }                                    from './modules/merge_fastp_json'
include { trimAndAlign }                                      from './modules/trim_and_align'
include { mergeAndPicodup }                                   from './modules/merge_and_picodup'
include { methylDackel_mbias }                                from './modules/methyldackel_mbias'
include { methylDackel_extract }                              from './modules/methyldackel_extract'
include { extract_cytosine_report }                           from './modules/extract_cytosine_report'
include { combine_nonconverted_counts }                       from './modules/combine_nonconverted_counts'
include { convert_methylkit_to_bed }                          from './modules/convert_methylkit_to_bed'
include { prepare_target_bed }                                from './modules/prepare_target_bed'
include { intersect_bed_with_methylkit }                      from './modules/intersect_bed_with_methylkit'
include { group_bed_intersections }                           from './modules/group_bed_intersections'
include { concatenate_files as concat_intersections;
          concatenate_files as concat_positional_summaries;
          concatenate_files as concat_region_summaries;}      from './modules/concatenate_files'
include { gc_bias_curves }                                    from './subworkflows/gc_bias_curves.nf'
include { check_library_depth; depth_dependent_analysis }         from './subworkflows/depth_dependent_analysis.nf'
include { hasContigGroups }                                   from './lib/contig_groups.nf'
include { idx_stats }                                         from './modules/idx_stats'
include { flagstats }                                         from './modules/flagstats'
include { fastqc }                                            from './modules/fastqc'
include { insert_size_metrics }                               from './modules/insert_size_metrics'
include { picard_metrics }                                    from './modules/picard_metrics'
include { tasmanian }                                         from './modules/tasmanian'
include { find_switchback_reads }                             from './modules/find_switchback_reads'
include { aggregate_results }                                 from './modules/aggregate_results.nf'
include { multiqc }                                           from './modules/multiqc.nf'

def checkFileSize (path) {
    return path.toFile().length() >= 200   // Minimum size in bytes for a read file to be considered valid
}

workflow {
    main:

        // Minimum version: topic channels are stable here, preview (and unsupported) before it.
        // Checked inside the workflow because the strict parser (Nextflow 26.04+) rejects top-level statements.
        if (!nextflow.version.matches('>=25.04')) {
            error "This pipeline requires Nextflow >=25.04. Found: ${nextflow.version}."
        }

        // Registered before any other validation so ALL errors are caught
        registerEmailNotifications()

        if (!params.workflows.containsKey(params.workflow)) {
            error "The provided workflow '${params.workflow}' is not available. Available workflows: ${params.workflows.keySet().join(', ')}"
        }
        if (!params.workflow_version) {
            error "No version configured for workflow '${params.workflow}' in conf/workflow_versions.config"
        }
        if (!params.workflow_label) {
            error "No label configured for workflow '${params.workflow}' in conf/workflow_versions.config"
        }

        def workflow_content_hash = ''
        if (params.workflow_version != 'unspecified') {
            def project_dir = file("$workflow.projectDir")
            def workflow_entry_script = project_dir.resolve(params.workflows[params.workflow].entry_script)
            workflow_content_hash = workflowContentHash(workflow_entry_script, project_dir)

            if (!workflow.stubRun) {
                writeWorkflowContentManifest(
                    params.workflow,
                    workflow_content_hash,
                    workflow_entry_script,
                    project_dir,
                    "${params.outputDir}/pipeline_info/workflow_content_manifest_${params.trace_timestamp}.tsv"
                )
            }
        }

        if (params.genomes && params.genome && !params.genomes.containsKey(params.genome)) {
          exit 1, "The provided genome '${params.genome}' is not available in the genomes file. Currently the available genomes are ${params.genomes.keySet().join(", ")}"
        }

        if (!params.adapter_set || !params.adapters.containsKey(params.adapter_set)) {
            exit 1, "Must specify valid adapter_set. Currently the available adapter sets are ${params.adapters.keySet().join(", ")}"
        }
        adapter_fasta = params.adapters[params.adapter_set].fasta

         bams = channel.fromPath(params.ubam_dir + '/*.bam', checkIfExists: true)
               .map{it -> tuple(it.baseName, it)}

         def reference_list = params.genomes[params.genome]
         genome_fa = channel.value(reference_list.genome_fa)
         genome_fai = channel.value(reference_list.genome_fai)
         genome_dict = channel.value(reference_list.genome_dict)

        // Validate reference indices exist before running
        def ref = reference_list.bwa_index
        if (!file("${ref}.bwameth.c2t.amb").exists()) {
            exit 1, "bwameth index not found for ${ref}. Run: bwameth.py index ${ref}"
        }
        if (!file("${reference_list.genome_fa}.fai").exists()) {
            exit 1, "Fasta index (.fai) not found for ${reference_list.genome_fa}. Run: samtools faidx ${reference_list.genome_fa}"
        }
        if (!reference_list.genome_dict || !file(reference_list.genome_dict).exists()) {
            exit 1, "Sequence dictionary not found for ${reference_list.genome_fa}. Run: samtools dict ${reference_list.genome_fa} -o <ref>.dict"
        }

        passed_bams = bams.filter { _library, bam -> checkFileSize(bam) }
        failed_bams = bams.filter { _library, bam -> !checkFileSize(bam) }
        failed_library_names = failed_bams.map { library, _bam -> library }

        ////////// Filter libraries with insufficient reads //////////
        failed_library_names.collect().subscribe { names ->
            if (names.size() > 0) {
                def joined_names = names.join('<br>')
                sendMail(
                    to: params.email,
                    subject: 'File Read Check',
                    body: """
                    <html>
                      <body>
                        <p>The following libraries:<br> <strong>${joined_names}</strong> do not have enough reads. <br> Continuing with remaining libraries. </p>
                      </body>
                    </html>
                    """
                )
            }
        }

        ///////// Trim, align and mark duplicates //////////
        // Split each uBAM into byte-range chunks so trimming runs in parallel per chunk.
        chunk_size = params.bamslice_chunk_size as long
        bam_chunks = passed_bams.flatMap { library, bam ->
            def file_size = bam.size()
            def num_chunks = ((file_size + chunk_size - 1) / chunk_size) as long
            (0..<num_chunks).collect { i ->
                def start = i * chunk_size
                def end = Math.min(start + chunk_size, file_size)
                tuple(library, start, end)
            }
        }

        trimAndAlign(
            passed_bams.combine(bam_chunks, by:0),
            adapter_fasta,
            reference_list.bwa_index,
            genome_fa,
            genome_fai,
            genome_dict
        )
        mergeFastpJson( trimAndAlign.out.fastp_json.groupTuple() )

        mergeAndPicodup( trimAndAlign.out.bam_files.groupTuple() )
        md_bams = mergeAndPicodup.out.md_bams

        ///////// Methylation Calling //////////
        methylDackel_extract( md_bams, genome_fa, genome_fai, 'all' )
        methylDackel_mbias( md_bams, genome_fa, genome_fai )

        //////// Depth-dependent analyses, run only when enough libraries pass the depth check ////////
        if (!params.skip_depth_dependent) {
            def contig_groups = hasContigGroups(reference_list) ? file("${reference_list.gc_groups_dir}/contig_groups.tsv") : []
            check_library_depth( md_bams, contig_groups )
            depth_dependent_analysis(
                methylDackel_extract.out.cpg,
                genome_fa,
                contig_groups,
                [],
                md_bams,
                check_library_depth.out.ready,
                check_library_depth.out.table
            )
        }

        //////// Intersect methylKit files with target BED file ////////
        if (reference_list.target_bed && !params.skip_target_bed) {
            extract_cytosine_report( md_bams, genome_fa, genome_fai )
            convert_methylkit_to_bed( extract_cytosine_report.out.report, genome_fa, genome_fai )
            prepare_target_bed( reference_list.target_bed, params.target_bed_slop, genome_fa, genome_fai )
            intersect_bed_with_methylkit(
                convert_methylkit_to_bed.out.methylkit_bed,
                prepare_target_bed.out.bed,
                genome_fa,
                genome_fai
            )

            group_bed_intersections( intersect_bed_with_methylkit.out.tsv )

            concat_intersections(
                group_bed_intersections.out.intersections.collect(),
                "intersections"
            )
            concat_positional_summaries(
                group_bed_intersections.out.positional_summary.collect(),
                "positional_summaries"
            )
            concat_region_summaries(
                intersect_bed_with_methylkit.out.region_summary.collect(),
                "region_summaries"
            )
            
        }
        
        ///////// Collect statistics ///////
        gc_bias_curves( md_bams )
        idx_stats(  md_bams )
        flagstats( md_bams )
        fastqc( md_bams )
        picard_metrics( md_bams, genome_fa, genome_fai )
        tasmanian( md_bams, genome_fa, genome_fai )
        combine_nonconverted_counts( trimAndAlign.out.nonconverted_counts.groupTuple() )
        find_switchback_reads( md_bams, genome_fa )

        //////// Collect files for internal summaries //////////
        agg_opts = [
        ['--bam', mergeAndPicodup.out.md_bams.map{ row -> tuple(row[0], row[1]) }],
        ['--bai', mergeAndPicodup.out.md_bams.map{ row -> tuple(row[0], row[2]) }],
        ['--metadata_bam_file', bams],
        ['--fastp', mergeFastpJson.out.merged_json],
        ['--aln', picard_metrics.out.for_agg ],
        ['--gc', gc_bias_curves.out.for_agg ],
        ['--dup', mergeAndPicodup.out.log],
        ['--idx_stats', idx_stats.out.for_agg],
        ['--flagstat', flagstats.out.for_agg],
        ['--fastqc', fastqc.out.for_agg],
        ['--nonconverted_read_counts', combine_nonconverted_counts.out.for_agg ],
        ['--tasmanian', tasmanian.out.for_agg ],
        ['--combined_mbias_records', methylDackel_mbias.out.for_agg ],
        ['--fgbio_switchbacks', find_switchback_reads.out.for_agg ]
        ]
        
        // Same options as the aggregate except --gc; see gc_bias_curves' for_multiqc.
        multiqc_opts = agg_opts.collect { it[0] == '--gc' ? ['--gc', gc_bias_curves.out.for_multiqc] : it }
        if (!params.single_end) {
            insert_size_metrics( md_bams )
            multiqc_opts << ['--insert', insert_size_metrics.out.high_mapq]
            agg_opts << ['--insert', insert_size_metrics.out.for_agg]
        }

        if (hasContigGroups(reference_list)) {
            // A static property of the reference, not a process output, so it is attached to every
            // library; ngs-agg upserts on (genome_id, contig_name), making the repeat a no-op.
            agg_opts << ['--genome_contigs', md_bams.map { library, _bam, _bai ->
                tuple(library, file("${reference_list.gc_groups_dir}/contig_groups.tsv"))
            }]
        }

        if (params.enable_neb_agg) {
            agg_tuple = format_ngs_agg_opts(agg_opts)
            aggregate_results( agg_tuple, params.workflow_label, params.workflow_version, params.workflow_name_modifier ?: '', workflow_content_hash )
        }

        ////////// MultiQC analysis ///////////
        multiqc_tuple = format_ngs_agg_opts(multiqc_opts)
        versions_file = createVersionsFile(channel.topic('versions'))
        multiqc_files = multiqc_tuple.map{ row -> row[2] }.flatten().concat(versions_file).collect()

        multiqc( multiqc_files )
}
