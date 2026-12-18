def format_ngs_agg_opts(optlist) {
    '''
    optlist: list of lists of format:
        [
            [ opt1_name, Channel( val(library), results1 ) ], 
            [ opt2_name, Channel( val(library), results2 ) ], 
        ]
    
    Returns a channel of format: [lib, [opt1, opt2], [results1, results2]]
    '''

    // Initialize agg channel with first opt/value pair
    def agg_tuple = channel.of(optlist[0][0]).combine(optlist[0][1]).map{opt, lib, val -> [lib, [opt, val]]}
    // Add remaining opt/value pairs
    optlist[1..-1].each { item ->
        def lib_opt_val = channel.of(item[0]).combine(item[1]).map{opt, lib, val -> [lib, [opt, val]]}
        agg_tuple = agg_tuple.join(lib_opt_val)
    }
    // Transpose to change from (lib, [opt1, val1], [opt2, val2]) to (lib, [opt1, opt2], [val1, val2])
    agg_tuple = agg_tuple.map{ row -> [row[0]] + row[1..-1].transpose() }

    return agg_tuple
}


process aggregate_results {
    tag { library }
    conda "bioconda::samtools=1.9 git=2.40.1"
    publishDir "${params.outputDir}/aggregate_results"
    label 'process_single'

    input:
	tuple val(library), val(ngs_agg_opts), path(ngs_agg_paths)
    val(workflow_name)
    val(workflow_version)
    val(workflow_name_modifier)
    val(workflow_content_hash)

    output:
        path("*arguments.txt")

    script:
    def opt_val = [ngs_agg_opts, ngs_agg_paths].transpose().collect{ opt, fp -> "${opt} ${fp}" }.join(' ')
    opt_val = opt_val.replaceFirst(/fastqc.zip/, "fastqc/fastqc_data.txt")

    def workflow_name_modifier_arg = workflow_name_modifier ? "--workflow_name_modifier \"${workflow_name_modifier}\"" : ''
    def workflow_content_hash_arg = workflow_content_hash ? "--workflow_content_hash \"${workflow_content_hash}\"" : ''
    // Override the flowcell the loader reads from the BAM. Use it when a library spans several
    // flowcells and must load against one (external) run.
    def flowcell_arg = params.agg_flowcell ? "--flowcell \"${params.agg_flowcell}\"" : ''
    // Load a development checkout: skip the content hash check, and record an unregistered version
    // against the loader's '<version>-dev' placeholder.
    def dev_mode_arg = params.agg_dev_mode ? '--dev_mode' : ''

    """
    echo "${opt_val}" | sed 's/--/\\n--/g' > ${library}.arguments.txt
    unzip -o *fastqc.zip

    export GIT_HASH=\$(git -C "${workflow.projectDir}" log -1 --pretty=format:"%H")

    export RBENV_VERSION=\$(cat ${params.path_to_ngs_agg}/.ruby-version)
    RAILS_ENV=production \
    ${params.path_to_ngs_agg}/bin/bundle exec \
    ${params.path_to_ngs_agg}/aggregate_results.rb \\
        --workflow "${workflow_name}" \\
        --workflow_version "${workflow_version}" \\
        ${workflow_name_modifier_arg} \\
        ${workflow_content_hash_arg} \\
        ${flowcell_arg} \\
        ${dev_mode_arg} \\
        --commit_hash \$GIT_HASH \\
        --contact_email "${params.email}" \\
        ${opt_val} \\

    """
    stub:
    def opt_val = [ngs_agg_opts, ngs_agg_paths].transpose().collect{ opt, fp -> "${opt} ${fp}" }.join(' ')
    """
    echo "${opt_val}" | sed 's/--/\\n--/g' > ${library}.arguments.txt
    echo "--workflow ${workflow_name}" >> ${library}.arguments.txt
    """
}
