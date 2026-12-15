nextflow.enable.dsl=2

params.mk_files = '*.methylKit.gz'
params.bam_files_glob = '*.md.{bam,bam.bai}'
params.tmp_dir =  '/tmp/'
params.output_dir = 'feature_cov.output'
params.mouse = false
params.human_t2t2 = false
params.context = 'CpG'  // methylation context(s) to analyse; comma-separated for multiple: 'CpG,CHG,CHH'

// Path to locally cached reference files used by the --mouse and --human_t2t2 shortcuts.
// Override with --local_ref_files_path for a different location.
params.local_ref_files_path = "${System.getenv('HOME')}/nebnext_projects/em-seq/em-seq_ref_files"

// Genome-specific params declared once with null defaults.
// Set these on the CLI for a custom assembly; --mouse and --human_t2t2 pre-populate them.
// cpg_chr_lookup / refseq_chr_lookup are awk column specs (src_col,dest_col) translating
// assembly-report accession IDs to the chromosome naming used in BAMs and GTF/SAF files.
params.genome                   = null
params.ucsc_cpg_islands_gtf     = null
params.cpg_chr_lookup           = null  // e.g. '$10,$5' (mouse) or '$10,$10' (T2T)
params.refseq_gff_url           = null
params.ncbi_assembly_report_url = null
params.refseq_chr_lookup        = null  // e.g. '$7,$5' (mouse) or '$7,$10' (T2T)
params.epd_promoter_bed_url     = null
params.old_new_chain_url        = null

// The feature processes publish here (modules/feature_coverage.nf). The include
// comes after it because a module sees only the params that exist when it is included.
params.feature_cov_output_dir = params.output_dir
include { feature_coverage } from './subworkflows/feature_coverage.nf'

// Resolve effective values: CLI param > preset default > null.
// Collected into a single `params.ref` map so references throughout the file are
// unambiguous (params.ref.genome, params.ref.cpg_chr_lookup, …) and won't shadow
// bash variables inside process script blocks.
def resolveGenomeRefs() {
    // Preset maps for known assemblies. Using local maps rather than re-assigning params
    // avoids Nextflow lint warnings about params being defined multiple times.
    def mouse_preset = [
        genome:                   "${params.local_ref_files_path}/grcm39+meth_controls.fa",
        ucsc_cpg_islands_gtf:     "${params.local_ref_files_path}/grcm39_cpg_islands.gtf",
        cpg_chr_lookup:           '$10,$5',  // assembly report col10 (chrN) -> col5 (GenBank accession)
        refseq_gff_url:           'https://ftp.ncbi.nlm.nih.gov/genomes/refseq/vertebrate_mammalian/Mus_musculus/annotation_releases/109/GCF_000001635.27_GRCm39/GCF_000001635.27_GRCm39_genomic.gff.gz',
        ncbi_assembly_report_url: 'https://ftp.ncbi.nlm.nih.gov/genomes/refseq/vertebrate_mammalian/Mus_musculus/annotation_releases/109/GCF_000001635.27_GRCm39/GCF_000001635.27_GRCm39_assembly_report.txt',
        refseq_chr_lookup:        '$7,$5',   // NC_ accession -> GenBank chr name
        epd_promoter_bed_url:     'https://epd.expasy.org/ftp/epdnew/M_musculus/003/Mm_EPDnew_003_mm10.bed',
        old_new_chain_url:        'http://hgdownload.cse.ucsc.edu/goldenPath/mm10/liftOver/mm10ToMm39.over.chain.gz',
    ]
    def t2t_preset = [
        genome:                   "${params.local_ref_files_path}/T2T_chm13v2.0+meth_controls.fa",
        ucsc_cpg_islands_gtf:     "${params.local_ref_files_path}/human_t2t_cpg_islands.gtf",
        cpg_chr_lookup:           '$10,$10',  // T2T: col10 used for both source and dest
        refseq_gff_url:           'https://ftp.ncbi.nlm.nih.gov/genomes/refseq/vertebrate_mammalian/Homo_sapiens/annotation_releases/110/GCF_009914755.1_T2T-CHM13v2.0/GCF_009914755.1_T2T-CHM13v2.0_genomic.gff.gz',
        ncbi_assembly_report_url: 'https://ftp.ncbi.nlm.nih.gov/genomes/refseq/vertebrate_mammalian/Homo_sapiens/annotation_releases/110/GCF_009914755.1_T2T-CHM13v2.0/GCF_009914755.1_T2T-CHM13v2.0_assembly_report.txt',
        refseq_chr_lookup:        '$7,$10',   // NC_ accession -> chr1-style name
        epd_promoter_bed_url:     'https://epd.expasy.org/ftp/epdnew/human/006/Hs_EPDnew_006_hg38.bed',
        old_new_chain_url:        'https://hgdownload.soe.ucsc.edu/goldenPath/hg38/liftOver/hg38ToHs1.over.chain.gz',
    ]
    def preset = params.mouse ? mouse_preset : (params.human_t2t2 ? t2t_preset : [:])

    def ref = [
        genome:                   params.genome                   ?: preset.genome,
        ucsc_cpg_islands_gtf:     params.ucsc_cpg_islands_gtf     ?: preset.ucsc_cpg_islands_gtf,
        cpg_chr_lookup:           params.cpg_chr_lookup           ?: preset.cpg_chr_lookup,
        refseq_gff_url:           params.refseq_gff_url           ?: preset.refseq_gff_url,
        ncbi_assembly_report_url: params.ncbi_assembly_report_url ?: preset.ncbi_assembly_report_url,
        refseq_chr_lookup:        params.refseq_chr_lookup        ?: preset.refseq_chr_lookup,
        epd_promoter_bed_url:     params.epd_promoter_bed_url     ?: preset.epd_promoter_bed_url,
        old_new_chain_url:        params.old_new_chain_url        ?: preset.old_new_chain_url,
    ]

    // Validate all required genome values are set
    def missing = ref.findAll { _k, v -> v == null }.keySet().toList()
    if (missing) {
        error """\
            Missing required genome parameters: ${missing.join(', ')}
            Use --mouse or --human_t2t2 for preset assemblies, or provide these params directly for a custom assembly.
            """.stripIndent()
    }
    return ref
}

params.ref = resolveGenomeRefs()


workflow {
    // Each methylKit's sample_id is its basename (<library>_<context>), as before.
    methylkits = channel.fromPath(params.mk_files)
        .map{ it -> tuple(it.baseName.split(".methylKit")[0], it.baseName.split(".methylKit")[0].split("_")[-1], it)}
        .filter{ _sample_id, context, _methylkit -> params.context.tokenize(',').contains(context) }
    // No methylKit files is allowed (coverage-only plots) but easy to do by accident, so say so.
    methylkits.count().subscribe { n ->
        if (n == 0) {
            log.warn "No methylKit files match --mk_files '${params.mk_files}' for context ${params.context}: " +
                "the feature plots will show coverage only."
        }
    }

    feature_coverage(
        channel.fromFilePairs(params.bam_files_glob, checkIfExists: true),
        methylkits,
        params.ref,
        channel.value(file("${params.ref.genome}.fai", checkIfExists: true)),
        channel.value(true)
    )
}
