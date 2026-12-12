process SNP_DISCOVERY {

    tag "${group}.${chr}"
    label 'process_medium'

    input:
    tuple val(group), val(chr), path(bams), path(bais)
    tuple path(ref), path(fai)

    output:
    tuple val(group), val(chr), path("${group}.${chr}.mafs.gz"), emit: mafs
    tuple val("${task.process}"), val('angsd'), eval("angsd 2>&1 | head -1"), topic: versions

    script:
    """
    ls *.bam > ${group}.bamlist
    n=\$(wc -l < ${group}.bamlist)
    minind=\$(( (n * 3 + 3) / 4 ))
    angsd -bam ${group}.bamlist -r ${chr} -ref ${ref} -nThreads ${task.cpus} \\
    -GL 2 -doMajorMinor 1 -doMaf 1 -SNP_pval 1e-6 -doCounts 1 \\
    -setMaxDepth ${params.max_depth[group]} -minInd \$minind \\
    -minMapQ 30 -minQ 20 -baq 1 -C 50 -uniqueOnly 1 -remove_bads 1 -only_proper_pairs 1 \\
    -out ${group}.${chr}
    """
}
