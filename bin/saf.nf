process SAF {

    tag "${group}.${chr}"
    label 'process_medium'

    input:
    tuple val(chr), val(group), path(bams), path(bais), path(sites), path(sites_bin), path(sites_idx)
    tuple path(ref), path(fai)

    output:
    tuple val(group), val(chr), path("${group}.${chr}.saf.idx"), path("${group}.${chr}.saf.gz"), path("${group}.${chr}.saf.pos.gz"), emit: saf
    tuple val("${task.process}"), val('angsd'), eval("angsd 2>&1 | head -1"), topic: versions

    script:
    def sites_arg = params.paralog_mask ? "-sites ${sites}" : ""
    """
    ls *.bam > ${group}.bamlist
    n=\$(wc -l < ${group}.bamlist)
    minind=\$(( (n + 1) / 2 ))
    angsd -bam ${group}.bamlist -r ${chr} ${sites_arg} -ref ${ref} -anc ${ref} -nThreads ${task.cpus} \\
    -GL 2 -doSaf 1 -doCounts 1 \\
    -setMaxDepth ${params.max_depth[group]} -minInd \$minind \\
    -minMapQ 30 -minQ 20 -uniqueOnly 1 -remove_bads 1 -only_proper_pairs 1 \\
    -out ${group}.${chr}
    """
}
