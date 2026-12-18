// Feature coverage and methylation for a set of libraries.
//
// The features are six RefSeq categories (exon, CDS, gene, mRNA, mRNAexon, mRNAexon1), CpG
// islands and EPD promoters. featureCounts counts reads per feature and mosdepth gives the
// mean per-base depth per category. With methylKit files, each feature also gets its mean
// methylation over Cs with at least 5 reads. Without them the plots show coverage only.
//
// feature_cov_meth.nf runs this on its own. Once enough libraries pass the run-level depth
// check, depth_dependent.nf runs it on all supplied libraries and adds the results to the report.

include { fetch_chain_file; fetch_refseq_assembly_report; clean_epd_gtf; epd_promoter_counts;
          clean_cpg_islands_gtf; cpg_island_counts; refseq_feature_download; refseq_feature_gffs;
          feature_methylation; combine_feature_methylation; refseq_feature_counts; feature_depth_bokeh;
          feature_regions_bed; mosdepth_feature_depth; feature_cov_meth_bokeh; combine_counts } from '../modules/feature_coverage'

workflow feature_coverage {
    take:
        bams         // tuple(id, [bam, bai]); the id names the library in the mosdepth outputs
        methylkits   // tuple(sample_id, context, methylKit); may be empty
        annotations  // map: old_new_chain_url, ncbi_assembly_report_url, epd_promoter_bed_url,
                     //      ucsc_cpg_islands_gtf, refseq_gff_url, cpg_chr_lookup, refseq_chr_lookup
        genome_fai   // value: index of the FASTA the BAMs were aligned to
        go           // value: true starts the work; depth_dependent.nf passes its depth check here

    main:
        // The annotation downloads wait on go, so nothing runs for a set that fails the depth check.
        start = go.filter { g -> g }
        chain_file = fetch_chain_file( start.map { _g -> annotations.old_new_chain_url } )
        assembly_report = fetch_refseq_assembly_report( start.map { _g -> annotations.ncbi_assembly_report_url } )
        epd_promoters_gtf = clean_epd_gtf(
            start.map { _g -> annotations.epd_promoter_bed_url }, assembly_report, chain_file, annotations.cpg_chr_lookup )
        cpg_islands_gtf = clean_cpg_islands_gtf(
            start.map { _g -> file(annotations.ucsc_cpg_islands_gtf, checkIfExists: true) }, assembly_report,
            annotations.cpg_chr_lookup )
        refseq_gff = refseq_feature_download( start.map { _g -> annotations.refseq_gff_url } )

        bam_files = bams.map { _id, files -> files.find { f -> f.name.endsWith('.bam') } }.collect()
        epd_counts = epd_promoter_counts( epd_promoters_gtf, bam_files )
        cpg_island_counts( cpg_islands_gtf, bam_files )

        refseq_feature_gffs( refseq_gff, assembly_report,
            channel.of('exon', 'CDS', 'gene', 'mRNA', 'mRNAexon', 'mRNAexon1'),
            annotations.refseq_chr_lookup, genome_fai )
        feature_gffs = refseq_feature_gffs.out[0]
        feature_safs = refseq_feature_gffs.out[1]

        // Mean methylation per feature, per library and context
        feature_methylation(
            feature_gffs
                .concat(cpg_islands_gtf.map { gtf -> tuple('cpg_islands', gtf) })
                .concat(epd_promoters_gtf.map { gtf -> tuple('epd_promoters', gtf) })
                .combine(methylkits)
        )
        combine_feature_methylation( feature_methylation.out.groupTuple(by: [0, 1]) )

        // Read counts per feature, and the per-feature depth plot
        feature_counts = refseq_feature_counts( feature_safs, bam_files )
        combined_counts = combine_counts( feature_counts.collect(), cpg_island_counts.out.counts, epd_counts )
        feature_depth_bokeh( combined_counts )

        // One dot per feature category per library: relative coverage (mean per-base depth
        // from mosdepth) and mean methylation.
        regions_bed = feature_regions_bed(
            feature_safs.map { _feature, saf -> saf }.collect(), cpg_islands_gtf, epd_promoters_gtf )
        mosdepth_feature_depth( bams, regions_bed )
        feature_cov_meth_bokeh(
            mosdepth_feature_depth.out.regions.collect(),
            mosdepth_feature_depth.out.summary.collect(),
            // ifEmpty: with no methylKit files the plot still runs, showing coverage only.
            combine_feature_methylation.out.collect().ifEmpty([])
        )

    emit:
        combined_counts = combined_counts                     // combined_feature_counts.tsv
        summary = feature_cov_meth_bokeh.out[1]               // feature_cov_meth_summary.tsv
}
