process BEAGLE {

    tag "${group}.${chr}"
    label 'process_medium'

    input:
    tuple val(group), val(chr), path(bams), path(bais)
    tuple path(ref), path(fai)

    output:
    tuple val(group), val(chr), path("${group}.${chr}.beagle.gz"), emit: beagle
    tuple val(group), path("${group}.bamlist"), emit: bamlist
    tuple val("${task.process}"), val('angsd'), eval("angsd 2>&1 | head -1"), topic: versions

    script:
    """
    ls *.bam > ${group}.bamlist
    n=\$(wc -l < ${group}.bamlist)
    minind=\$(( (n * 3 + 3) / 4 ))
    angsd -bam ${group}.bamlist -r ${chr} -ref ${ref} -nThreads ${task.cpus} \\
    -GL 2 -doGlf 2 -doMajorMinor 1 -doMaf 1 -SNP_pval 1e-6 -minMaf 0.05 -doCounts 1 \\
    -setMaxDepth ${params.max_depth[group]} -minInd \$minind \\
    -minMapQ 30 -minQ 20 -uniqueOnly 1 -remove_bads 1 -only_proper_pairs 1 \\
    -out ${group}.${chr}
    """
}

process PCANGSD {

    tag "${group}"
    label 'process_medium'

    input:
    tuple val(group), path(beagles), path(bamlist)

    output:
    tuple val(group), path("${group}.cov"), emit: cov
    tuple val(group), path("${group}.order.txt"), emit: order
    tuple val("${task.process}"), val('pcangsd'), val('1.36.4'), topic: versions

    script:
    """
    ls ${group}.*.beagle.gz > beagles.txt
    zcat \$(head -1 beagles.txt) | head -1 > ${group}.beagle
    for f in \$(cat beagles.txt); do zcat \$f | tail -n +2 >> ${group}.beagle; done
    gzip ${group}.beagle
    pcangsd -b ${group}.beagle.gz -o ${group} -t ${task.cpus}
    sed 's/.clipped.bam\$//' ${bamlist} > ${group}.order.txt
    """
}
