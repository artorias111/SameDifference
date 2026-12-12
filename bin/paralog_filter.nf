process PARALOG_FILTER {

    tag "${chr}"
    label 'process_low'

    input:
    tuple val(chr), path(lrs)
    tuple path(ref), path(fai)

    output:
    tuple val(chr), path("${chr}.keep.sites"), path("${chr}.keep.sites.bin"), path("${chr}.keep.sites.idx"), emit: sites
    tuple val(chr), path("${chr}.paralog.tsv"), emit: flagged
    tuple val("${task.process}"), val('angsd'), eval("angsd 2>&1 | head -1"), topic: versions

    script:
    """
    cat ${lrs} | awk -v lr=${params.paralog_lr} '\$5 > lr {print \$1"\\t"\$2}' | sort -k2,2n -u > ${chr}.paralog.tsv
    len=\$(awk -v c=${chr} '\$1 == c {print \$2}' ${fai})
    awk -v c=${chr} -v len=\$len 'BEGIN {s = 1} {if (\$2 > s) print c"\\t"s"\\t"\$2-1; s = \$2 + 1} END {if (s <= len) print c"\\t"s"\\t"len}' ${chr}.paralog.tsv > ${chr}.keep.sites
    angsd sites index ${chr}.keep.sites
    """
}
