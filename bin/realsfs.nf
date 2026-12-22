process REALSFS {

    tag "${group}.${chr}"
    label 'process_medium'

    input:
    tuple val(group), val(chr), path(saf_idx), path(saf_gz), path(saf_pos)

    output:
    tuple val(group), val(chr), path("${group}.${chr}.sfs"), emit: sfs
    tuple val("${task.process}"), val('angsd'), eval("angsd 2>&1 | head -1"), topic: versions

    script:
    """
    realSFS ${saf_idx} -fold 1 -P ${task.cpus} > ${group}.${chr}.sfs
    """
}

process FST {

    tag "${a}.${b}.${chr}"
    label 'process_medium'

    input:
    tuple val(a), val(b), val(chr), path(saf_a), path(saf_b)

    output:
    tuple val(a), val(b), val(chr), path("${a}.${b}.${chr}.2dsfs"), emit: sfs2d
    tuple val(a), val(b), val(chr), path("${a}.${b}.${chr}.fst.idx"), path("${a}.${b}.${chr}.fst.gz"), emit: fst
    tuple val(a), val(b), val(chr), path("${a}.${b}.${chr}.fst.stats"), emit: stats
    tuple val("${task.process}"), val('angsd'), eval("angsd 2>&1 | head -1"), topic: versions

    script:
    """
    realSFS ${a}.${chr}.saf.idx ${b}.${chr}.saf.idx -P ${task.cpus} > ${a}.${b}.${chr}.2dsfs
    realSFS fst index ${a}.${chr}.saf.idx ${b}.${chr}.saf.idx -sfs ${a}.${b}.${chr}.2dsfs -whichFst 1 -fstout ${a}.${b}.${chr}
    realSFS fst stats ${a}.${b}.${chr}.fst.idx > ${a}.${b}.${chr}.fst.stats
    """
}
