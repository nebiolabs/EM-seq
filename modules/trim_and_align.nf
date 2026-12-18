process trimAndAlign {
    label 'high_cpu'
    tag { library }
    conda "conda-forge::python=3.10 bioconda::bwameth=0.2.10 bioconda::mark-nonconverted-reads=1.2 bioconda::samtools=1.22 bioconda::bamslice=0.2.4 bioconda::fgumi=0.7.0"
    publishDir "${params.outputDir}/bwameth_align", mode: 'symlink'

    input:
        tuple val(library), path(bam), val(start_offset), val(end_offset)
        path(adapter_fasta)
        val(bwa_index)
        path(genome_fa)
        path(genome_fai)
        path(genome_dict)

    output:
        tuple val(library), path("${chunk}.aln.bam"), emit: bam_files
        tuple val(library), val(chunk), path("${chunk}.fastp.json"), emit: fastp_json
        tuple val(library), path("${chunk}.nonconverted_counts.tsv"), emit: nonconverted_counts
        tuple val("${task.process}"), val('samtools'), eval('samtools --version | head -n 1 | sed \'s/^samtools //\''), topic: versions
        tuple val("${task.process}"), val('bwameth'), eval("bwameth.py --version | sed 's/^bwa-meth.py //'"), topic: versions
        tuple val("${task.process}"), val('python'), eval('python --version | sed \'s/^Python //\''), topic: versions
        tuple val("${task.process}"), val('bamslice'), eval('bamslice --version | cut -f 2 -d " "'), topic: versions
        tuple val("${task.process}"), val('fgumi'), eval('fgumi --version | cut -f 2 -d " "'), topic: versions
        tuple val("${task.process}"), val('bamadap'), eval("${params.bamadap_bin} --version | cut -f 2 -d ' '"), topic: versions

    script:
    chunk = "${library}_${start_offset}_${end_offset}"
    // Reserve three CPUs for bwameth's conversion/post-processing and marking.
    // Smaller allocations run each stage separately, with minimum aligner threads.
    def streaming = task.cpus >= 6
    def trim_cpus = streaming ? Math.min(4, (task.cpus - 3).intdiv(3)) : Math.min(4, task.cpus)
    def zip_cpus = streaming ? Math.min(2, (task.cpus - 3).intdiv(3)) : Math.min(2, task.cpus)
    def align_cpus = streaming ? task.cpus - trim_cpus - zip_cpus - 3 : Math.max(1, task.cpus - 2)
    // samtools -@ counts additional threads; sorting runs after the other stages.
    def sort_cpus = task.cpus - 1
    def sort_mem_gb = Math.max(1, (task.memory.toGiga() * 5).intdiv(8).intdiv(task.cpus))
    def bwameth_pairing = params.single_end ? '' : '-p'
    def stages = [
        """
        ${params.bamadap_bin} --input "\${slice_path}" --format fastq --no-mate-suffix \\
            -l 2 --disable-quality-filtering \\
            --adapter-fasta ${adapter_fasta} \${trim_polyg} \\
            --threads ${trim_cpus} --json "${chunk}.fastp.json"
        """.stripIndent().trim(),
        """bwameth.py -t ${align_cpus} --read-group "\${rg_line}" --reference ${bwa_index} ${bwameth_pairing} - 2> "${library}.log.bwamem" """.trim(),
        """mark-nonconverted-reads.py --reference ${bwa_index} 2> "${chunk}.nonconverted_counts.tsv" """.trim(),
        """
        fgumi zipper --unmapped "\${slice_path}" --reference ${genome_fa} \\
            --exclude-missing-reads true --threads ${zip_cpus} --compression-level 0
        """.stripIndent().trim()
    ]
    def stage_files = ['trimmed.fastq', 'aligned.sam', 'marked.sam', 'zipped.bam']
    def alignment = streaming
        ? stages.join(' | \\\n') + ' > "${slice_dir}/zipped.bam"'
        : stages.withIndex().collect { command, i ->
            command + (i ? " < \"\${slice_dir}/${stage_files[i - 1]}\"" : '') +
                " > \"\${slice_dir}/${stage_files[i]}\""
        }.join('\n')
    """
    slice_dir=\$(mktemp -d "${params.tmp_dir}/${chunk}.XXXXXX")
    slice_path="\${slice_dir}/${chunk}.slice.bam"
    # Give each task a unique local slice directory and remove it on every exit.
    trap 'rm -rf -- "\${slice_dir}"' EXIT

    set +o pipefail
    inst_name=\$(samtools view ${bam} | head -n 1 | cut -d ":" -f 1)
    rg_line=\$(samtools view -H ${bam} | grep "^@RG" | sed 's/\\t/\\\\t/g' | head -n1)
    set -o pipefail
    trim_polyg=\$(echo "\${inst_name}" | awk '{if (\$1~/^A0|^NB|^NS|^VH|^LH/) {print "--trim-poly-g"} else {print ""}}')

    # we write this to a temporary file on local storage so 
    # that both bamadap and fgumi can access it simply
    bamslice --input ${bam} --start-offset ${start_offset} --end-offset ${end_offset} \\
        --format bam --output "\${slice_path}"

    ${alignment}
    samtools sort -T "\${slice_dir}/samtools_sort_tmp" -@ ${sort_cpus} \\
        -m ${sort_mem_gb}G -o "${chunk}.aln.bam" "\${slice_dir}/zipped.bam"
    """

    stub:
    chunk = "${library}_${start_offset}_${end_offset}"
    // bamadap/picodup aren't on bioconda yet, so CI can't install real binaries; -stub-run
    // instead replays real output this exact chunk produced on a genuine (local-machine)
    // run of the real pipeline against these same fixtures, captured once under
    // tests/fixtures/stub_outputs/. Regenerate those fixtures if trim_and_align.nf's
    // logic, its conda pins, or the test fixtures themselves change.
    def fixture_dir = "${workflow.projectDir}/tests/fixtures/stub_outputs/trim_and_align"
    """
    cp ${fixture_dir}/${chunk}.aln.bam .
    cp ${fixture_dir}/${chunk}.fastp.json .
    cp ${fixture_dir}/${chunk}.nonconverted_counts.tsv .
    touch ${library}.log.bwamem
    """
}
