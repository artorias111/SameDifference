process THETAS {

    tag "${group}.${chr}"
    label 'process_low'

    input:
    tuple val(group), val(chr), path(saf_idx), path(saf_gz), path(saf_pos), path(sfs)

    output:
    tuple val(group), val(chr), path("${group}.${chr}.thetas.idx"), path("${group}.${chr}.thetas.gz"), emit: thetas
    tuple val(group), val(chr), path("${group}.${chr}.thetas.idx.pestPG"), emit: stats
    tuple val(group), val(chr), path("${group}.${chr}.win50k.pestPG"), emit: windows
    tuple val("${task.process}"), val('angsd'), eval("angsd 2>&1 | head -1"), topic: versions

    script:
    """
    realSFS saf2theta ${saf_idx} -sfs ${sfs} -fold 1 -outname ${group}.${chr}
    thetaStat do_stat ${group}.${chr}.thetas.idx
    thetaStat do_stat ${group}.${chr}.thetas.idx -win 50000 -step 50000 -outnames ${group}.${chr}.win50k
    """
}
