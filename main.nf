#!/usr/bin/env nextflow

include { TRIM_READS } from './bin/fastp.nf'
include { SEQKIT_STATS } from './bin/seqkit.nf'
include { PREP_REFERENCE } from './bin/prep_reference.nf'
include { MAP } from './bin/map.nf'
include { CLIP_OVERLAP } from './bin/clip_overlap.nf'
include { INDEX_BAM; SAMTOOLS_STATS; MOSDEPTH } from './bin/bam_qc.nf'
include { DEPTH_DIST } from './bin/angsd_depth.nf'
include { SNP_DISCOVERY } from './bin/snp_discovery.nf'
include { NGSPARALOG } from './bin/ngsparalog.nf'
include { PARALOG_FILTER } from './bin/paralog_filter.nf'
include { SAF } from './bin/saf.nf'
include { REALSFS; FST } from './bin/realsfs.nf'
include { THETAS } from './bin/thetas.nf'
include { BEAGLE; PCANGSD } from './bin/pcangsd.nf'

workflow align {
    take:
    samplesheet
    reference

    main:
    reads = channel.fromPath(samplesheet)
        .splitCsv(header: true)
        .map { row ->
            def meta = [id: row.sample]
            def fastq_1 = file(row.fastq_1, checkIfExists: true)
            def fastq_2 = file(row.fastq_2, checkIfExists: true)

            tuple(meta, fastq_1, fastq_2)
        }

    PREP_REFERENCE(reference)

    TRIM_READS(reads)

    trimmed = TRIM_READS.out.reads
        .map { _meta, r1, r2 -> [r1, r2] }
        .flatten()
        .collect()
    SEQKIT_STATS(trimmed)

    MAP(TRIM_READS.out.reads, PREP_REFERENCE.out.reference)
    CLIP_OVERLAP(MAP.out.bam)
    INDEX_BAM(CLIP_OVERLAP.out.bam)
    SAMTOOLS_STATS(INDEX_BAM.out.bam)
    MOSDEPTH(INDEX_BAM.out.bam)
}

workflow gl {
    take:
    bams_sheet
    chroms
    reference

    main:
    bam_ch = channel.fromPath(bams_sheet)
            .splitCsv(header: true)
            .map { row -> tuple(row.group, file(row.bam, checkIfExists: true), file("${row.bam}.bai", checkIfExists: true))}
            .groupTuple(by: 0)
            .combine(chroms)
            .map { group, bams, bais, chrom -> tuple(group, chrom, bams, bais) }

    DEPTH_DIST(bam_ch, reference)

    pca_ch = bam_ch.filter { row -> row[0] == params.pca_group }
    BEAGLE(pca_ch, reference)
    beagle_ch = BEAGLE.out.beagle
            .map { group, _chr, beagle -> tuple(group, beagle) }
            .groupTuple(by: 0, sort: true)
            .join(BEAGLE.out.bamlist.unique { row -> row[0] }, by: 0)
    PCANGSD(beagle_ch)

    species_ch = bam_ch.filter { row -> row[0] in params.paralog_groups }
    SNP_DISCOVERY(species_ch, reference)

    paralog_ch = SNP_DISCOVERY.out.mafs.join(bam_ch, by: [0, 1])
    NGSPARALOG(paralog_ch)

    filter_ch = NGSPARALOG.out.lr
                .map { _group, chr, lr -> tuple(chr, lr) }
                .groupTuple(by: 0, size: params.paralog_groups.size())
    PARALOG_FILTER(filter_ch, reference)

    saf_ch = bam_ch.map { group, chr, bams, bais -> tuple(chr, group, bams, bais) }
    if (params.paralog_mask) {
        saf_ch = saf_ch.combine(PARALOG_FILTER.out.sites, by: 0)
    }
    else {
        saf_ch = saf_ch.map { chr, group, bams, bais -> tuple(chr, group, bams, bais, [], [], []) }
    }
    SAF(saf_ch, reference)

    REALSFS(SAF.out.saf)

    theta_ch = SAF.out.saf.join(REALSFS.out.sfs, by: [0, 1])
    THETAS(theta_ch)

    if (params.fst_pairs) {
        saf_files = SAF.out.saf.map { group, chr, idx, gz, pos -> tuple(group, chr, [idx, gz, pos]) }
        fst_ch = channel.fromList(params.fst_pairs)
                .map { pair -> tuple(pair[0], pair[1]) }
                .combine(saf_files, by: 0)
                .map { a, b, chr, files_a -> tuple(b, chr, a, files_a) }
                .combine(saf_files, by: [0, 1])
                .map { b, chr, a, files_a, files_b -> tuple(a, b, chr, files_a, files_b) }
        FST(fst_ch)
    }
}

workflow {
    if (params.stage == 'align') {
        def reference = tuple([id: params.ref_name], file(params.ref, checkIfExists: true))
        align(params.samplesheet, reference)
    }
    else if (params.stage == 'gl') {
        if (!params.max_depth || !params.paralog_groups) {
            error "Set max_depth and paralog_groups in your params file"
        }
        if (!(params.paralog_mask instanceof Boolean)) {
            error "Set paralog_mask to true or false in your params file, not on the command line"
        }
        def reference = tuple(file(params.ref, checkIfExists: true), file("${params.ref}.fai", checkIfExists: true))

        chromosome_ch = channel.fromPath(params.chroms)
                    .splitText()
                    .map { chr -> chr.trim() }

        gl(params.bams, chromosome_ch, reference)
    }
    else {
        error "Unknown stage '${params.stage}'. Options: align, gl"
    }

    channel.topic('versions')
        .unique { row -> [row[1], row[2]] }
        .map { _proc, tool, version -> "${tool}\t${version}" }
        .collectFile(name: 'software_versions.tsv', storeDir: params.outdir, newLine: true, sort: true)
}
