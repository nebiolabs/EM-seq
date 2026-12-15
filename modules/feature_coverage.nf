// Feature coverage and methylation: featureCounts, mosdepth and per-feature mean methylation
// over RefSeq features, CpG islands and EPD promoters. subworkflows/feature_coverage.nf wires
// these together for feature_cov_meth.nf and depth_dependent.nf.
//
// Outputs publish to params.feature_cov_output_dir, which each entry script sets.

process fetch_chain_file {
    conda "curl"

    input:
        val url

    output:
        path('*.chain.gz')

    script:
    """
    curl -fsSL -o chain_file.chain.gz "${url}"
    """
}

process fetch_refseq_assembly_report {
    conda "curl"

    input:
        val url

    output:
        path('*.txt')

    script:
    """
    curl -fsSl "${url}" > assembly_report.txt
    """
}

process clean_epd_gtf {
    conda "curl ucsc-bedtogenepred ucsc-genepredtogtf crossmap"

    input:
        val(url)
        path(assembly_report)
        path(chain_file)
        val(chr_lookup)     // awk columns mapping assembly-report names to BAM contig names

    output:
        path('epd_promoters.gtf')

    script:
    """

    curl -fsSL "${url}" \
      | tr ' ' '\t' \
      | bedToGenePred /dev/stdin /dev/stdout \
      | genePredToGtf file /dev/stdin /dev/stdout \
      > epd_promoters_oldref.gtf && \
      CrossMap gff ${chain_file} epd_promoters_oldref.gtf epd_promoters_newref.gtf

    awk -v OFS='\\t' -v FS='\\t' 'NR==FNR {dict[\$1]=\$2; next} {\$1=dict[\$1]; print}' \
      <(grep -v '^#' ${assembly_report} | awk -v OFS='\\t' -v FS='\\t' '{print ${chr_lookup}}' | tr -d '\\r')  \
      <(zcat -f epd_promoters_newref.gtf | grep -v '^#') > epd_promoters.gtf
    """
}

process epd_promoter_counts{
    conda "subread=2.0.0"
    cpus 16

    input:
        path(gtf)
        path('*')

    output:
        path 'epd_promoter_counts.tsv'

    script:
    """
    featureCounts --primary ${params.count_dup_reads ? '' : '--ignoreDup'} -Q 10 -M -f -o -O --fraction -p -P -B -C \
        -a ${gtf} \
        --tmpDir ${params.tmp_dir} \
        -T ${task.cpus} \
        -o epd_promoter_counts.tsv *.bam
    """
}

process clean_cpg_islands_gtf {
    conda "gawk gzip"

    input:
        path ucsc_cpg_gtf
        path(assembly_report)
        val(chr_lookup)     // awk columns mapping assembly-report names to BAM contig names

    output:
        path('cpg_islands.uniqname.gtf')

    script:
    """
    awk -v OFS='\\t' -v FS='\\t' 'NR==FNR {dict[\$1]=\$2; next} {\$1=dict[\$1]; print}' \
      <(grep -v '^#' ${assembly_report} | awk -v OFS='\\t' -v FS='\\t' '{print ${chr_lookup}}' | tr -d '\\r')  \
      <(zcat -f ${ucsc_cpg_gtf} | grep -v '^#') \
      |  awk -v FS='\t' -v OFS='\t' '{print \$1,\$1":"\$4"-"\$5,\$3,\$4,\$5,\$6,\$7,\$8,\$9}' \
      > cpg_islands.uniqname.gtf
    """
}

process cpg_island_counts{
    conda "subread=2.0.0"

    cpus 16

    input:
        path gtf
        path('*')

    output:
        path 'cpg_island_counts.tsv', emit: counts

    script:
    """
    featureCounts --primary ${params.count_dup_reads ? '' : '--ignoreDup'} -Q 10 -M -f -o -O --fraction -p -P -B -C \
        -a ${gtf} \
        --tmpDir ${params.tmp_dir} \
        -T ${task.cpus} \
        -o cpg_island_counts.tsv *.bam
    """
}

process refseq_feature_download {
    conda "curl"

    input:
        val url

    output:
        path('*.gff')

    script:
    """
    curl -fsSl ${url} | zcat -f > refseq.gff
    """
}

process refseq_feature_gffs {
    tag {feature}
    conda "subread=2.0.0 bedtools=2.29.2"

    input:
        path(gff)
        path(assembly_report)
        val(feature)
        val(chr_lookup)     // awk columns mapping RefSeq accessions to BAM contig names
        path(genome_fai)

    output:
        tuple val(feature), path("${feature}.gff")
        tuple val(feature), path('*_flat.saf')

    script:
    """
    awk -v OFS='\\t' -v FS='\\t' 'NR==FNR {dict[\$1]=\$2; next} {\$1=dict[\$1]; print}' \
     <(grep -v '^#' ${assembly_report} \
       | awk -v OFS='\\t' -v FS='\\t' '{print ${chr_lookup}}' \
       | tr -d '\\r')  \
     <(zcat -f ${gff} | grep -v '^#') \
    | grep "GeneID:" \
    | grep -P -v "_alt\\t" \
    | grep -P -v "^na\\t" \
    | sed -r 's/;Dbxref(=[^;]*)GeneID:([^,;]+)([;,])/;gene_id=\\2;Dbxref\\1GeneID:\\2\\3/' \
    | awk  -v OFS='\\t' -v FS='\\t' \
       '(\$3=="exon") && (index(\$9,"gbkey=mRNA") > 0) && (index(\$9,"-1;Parent") > 0) \
          { print(\$1,\$2,"mRNAexon1",\$4,\$5,\$6,\$7,\$8,\$9); next }
        (\$3=="exon") && (index(\$9,"gbkey=mRNA") > 0) \
          { print(\$1,\$2,"mRNAexon",\$4,\$5,\$6,\$7,\$8,\$9); next }
        { print }
       ' > name_converted.gff

    # exons overlap, we want only the longest to avoid 0 cov exons from featureCounts
    flattenGTF -a name_converted.gff -o flat_name_converted.saf -t ${feature}

    # need to switch to bed for intersection later
    tail -n +2 flat_name_converted.saf \
     | awk -v OFS='\\t' -v FS='\\t' '{print \$2,\$3-1,\$4,\$1,"-",\$5}' \
     | bedtools sort -faidx ${genome_fai} -i /dev/stdin > ${feature}_flat.bed

    # filters by feature type
    awk -v type=${feature} -v OFS='\\t' -v FS='\\t' '(\$3==type) { print}' name_converted.gff > ${feature}.gff

    # only include those entries that intersect with the desired feature type, back to SAF format
    echo "GeneID\tChr\tStart\tEnd\tStrand" > ${feature}_flat.saf
    bedtools intersect -a ${feature}_flat.bed -b ${feature}.gff  -u \
    | awk -v OFS='\\t' -v FS='\\t' '{print \$4,\$1,\$2+1,\$3,\$6}' >> ${feature}_flat.saf
    """
}

process feature_methylation {
    tag {feature}
    conda "bedtools=2.29.2 htslib=1.9"
    memory '32 GB'

    input:
        tuple val(feature), val(feature_gff), val(sample_id), val(context), path(methylkit)

    output:
        tuple val(sample_id), val(context), path('*_methylation.tsv')

    script:
    // gff 9 columns:  CM000994.3      cmsearch        exon    3172239 3172348 .       +       .       ID=exon-X...
    // input:
    // chrBase chr     base    strand  coverage        freqC   freqT
    //CM000994.3.3050095      CM000994.3      3050095 F       4         0.00  100.00
    // "bed" (with additional columns): chr, base0, base1, methylation fraction, coverage
    // coverage >= 5
    // chr, start, end, chr:base0-base1, methylation proportion -> groupby column 4, mean of column 5
    """
    bedtools intersect -nonamecheck \
    -wa -wb -loj \
    -a ${feature_gff} -b <(zcat ${methylkit} | awk -v FS='\\t' -v OFS='\\t' 'NR>1 {print \$2, \$3-1, \$3, \$6/100, \$5}') \
    | awk -v FS='\\t' -v OFS='\\t' '\$14>=5 {print \$10,\$11,\$12,\$1":"\$4-1"-"\$5, \$13}' \
    | sort -k4,4 | bedtools groupby -g 4 -o mean -c 5 \
    > ${feature}_methylation.tsv
    """
}

process combine_feature_methylation {
    publishDir { "${params.feature_cov_output_dir}/features/${sample_id}/${context}" }, mode: 'copy'

    input:
        tuple val(sample_id), val(context), path(methylation_files)

    output:
        path('*combined_methylation.tsv')

    script:
    """
    echo 'Feature\tLocus\tMeth' > ${sample_id}_${context}_combined_methylation.tsv
    for f in ${methylation_files} ; do
        filebase=\$(basename "\${f}" _methylation.tsv)
        # Use awk to prepend the feature name — avoids SIGPIPE from 'yes | head'
        awk -v name="\${filebase}" -v OFS='\\t' 'NF && !/^[[:space:]]*\$/ && !/^#/ {print name, \$0}' "\${f}" \
            >> ${sample_id}_${context}_combined_methylation.tsv
    done
    """
}

process refseq_feature_counts {
    conda "subread=2.0.0"
    publishDir "${params.feature_cov_output_dir}", mode: 'copy'
    cpus 16

    input:
        tuple val(feature), path(feature_saf)
        path bam_files

    output:
        path '*_counts.tsv'

    script:
    """
    featureCounts --primary ${params.count_dup_reads ? '' : '--ignoreDup'} -Q 10 -M -f -O --fraction -p -P -B -C \
    -a ${feature_saf} -F SAF\
    -t ${feature} \
    -g 'ID' \
    --tmpDir ${params.tmp_dir} \
    -T ${task.cpus} \
    -o ${feature}_counts.tsv *.bam
    """
}

process feature_depth_bokeh {
    cpus 1
    memory '32 GB'
    conda "bokeh polars numpy"
    publishDir "${params.feature_cov_output_dir}", mode: 'copy'

    input:
        path(combined_counts)

    output:
        path('feature_depth_bokeh.html')

    script:
    """
    : library_order.py report_overlay.py  # imported modules, named so edits to them invalidate the cache
    feature_depth_bokeh.py ${combined_counts} -o feature_depth_bokeh.html
    """
}

// One BED of every feature region, category in column 4, for mosdepth --by. RefSeq
// categories come from their flattened SAFs (no overlaps within a category); CpG islands
// and EPD promoters from their GTF exon lines.
process feature_regions_bed {
    conda "conda-forge::gawk=5.3.1 conda-forge::coreutils=9.5"

    input:
        path(safs)          // <feature>_flat.saf, one per RefSeq category
        path(cpg_islands_gtf)
        path(epd_promoters_gtf)

    output:
        path('feature_regions.bed')

    script:
    """
    for saf in ${safs}; do
        feature=\$(basename "\${saf}" _flat.saf)
        awk -v FS='\\t' -v OFS='\\t' -v f="\${feature}" 'NR > 1 { print \$2, \$3 - 1, \$4, f }' "\${saf}"
    done > regions.unsorted.bed
    awk -v FS='\\t' -v OFS='\\t' '\$3 == "exon" && \$1 != "" { print \$1, \$4 - 1, \$5, "cpg_island" }' ${cpg_islands_gtf} >> regions.unsorted.bed
    awk -v FS='\\t' -v OFS='\\t' '\$3 == "exon" && \$1 != "" { print \$1, \$4 - 1, \$5, "epd_promoter" }' ${epd_promoters_gtf} >> regions.unsorted.bed
    sort -k1,1 -k2,2n -k3,3n regions.unsorted.bed > feature_regions.bed
    """
}

// Mean per-base depth over every feature region. The read filters follow featureCounts
// where mosdepth can. Both use MAPQ >= 10 and primary alignments only (no secondary or
// supplementary). Both drop duplicates unless --count_dup_reads. featureCounts also requires
// properly paired reads, which mosdepth cannot test for both paired and single-end data, so
// mosdepth keeps the reads of improper pairs. mosdepth counts the overlapping part of a read
// pair once.
process mosdepth_feature_depth {
    tag { id }
    cpus 4
    memory '8 GB'
    conda "bioconda::mosdepth=0.3.14"

    input:
        tuple val(id), path(bam_and_index)
        path(regions_bed)

    output:
        path("${id}.regions.bed.gz"), emit: regions
        path("${id}.mosdepth.summary.txt"), emit: summary

    script:
    def bam = bam_and_index.find { f -> f.name.endsWith('.bam') }
    // Unmapped, secondary, QC fail and supplementary, plus duplicate unless counting duplicates.
    def exclude_flags = params.count_dup_reads ? 2820 : 3844
    """
    mosdepth --threads ${task.cpus} --no-per-base --mapq 10 --flag ${exclude_flags} \\
        --by ${regions_bed} ${id} ${bam}
    """
}

process feature_cov_meth_bokeh {
    cpus 1
    memory '8 GB'
    conda "conda-forge::python=3.12 conda-forge::polars=1.31.0 conda-forge::bokeh=3.7.3 conda-forge::numpy=2.5.4"
    publishDir "${params.feature_cov_output_dir}", mode: 'copy'

    input:
        path(mosdepth_regions)
        path(mosdepth_summaries)
        path(methylation_files)

    output:
        path('feature_cov_meth.html')
        path('feature_cov_meth_summary.tsv')

    script:
    // [] when no methylKit files were given: the page then shows coverage only.
    def meth_arg = methylation_files ? "--methylation ${methylation_files}" : ''
    """
    : feature_depth_bokeh.py library_order.py report_overlay.py report_style.py  # imported modules, named so edits to them invalidate the cache
    feature_cov_meth_bokeh.py \\
        --regions ${mosdepth_regions} \\
        --summaries ${mosdepth_summaries} \\
        ${meth_arg}
    """
}

process combine_counts {
    publishDir "${params.feature_cov_output_dir}", mode: 'copy'

    input:
        path(feature_counts)
        path(cpg_counts)
        path(epd_counts)

   output:
       path('combined_feature_counts.tsv')

   script:
   """
   echo -n 'File\t' > combined_feature_counts.tsv
   # Read the header directly with awk to avoid SIGPIPE from grep|head
   awk '!/^[[:space:]]*\$/ && !/^#/ {print; exit}' ${cpg_counts} >> combined_feature_counts.tsv

   for f in ${feature_counts} ${cpg_counts} ${epd_counts}; do
       filebase=\$(basename "\${f}" _counts.tsv)
       # Count data lines without piping through head/wc on process substitutions
       lines=\$(grep -ve '^\\s*\$' -e '^#' "\${f}" | awk 'END{print NR}')
       # Use awk to repeat filebase n times instead of 'yes | head' (avoids SIGPIPE)
       paste <(awk -v n="\${lines}" -v name="\${filebase}" 'BEGIN{for(i=0;i<n;i++) print name}') \\
             <(grep -ve '^\\s*\$' -e '^#' "\${f}") | tail -n +2 >> combined_feature_counts.tsv
   done
   """
}
