process NGSPARALOG {

    tag "${group}.${chr}"
    label 'process_low'

    input:
    tuple val(group), val(chr), path(mafs), path(bams), path(bais)

    output:
    tuple val(group), val(chr), path("${group}.${chr}.lr"), emit: lr
    tuple val("${task.process}"), val('samtools'), eval("samtools --version | head -1 | sed 's/samtools //'"), topic: versions
    tuple val("${task.process}"), val('ngsParalog'), val('4334089'), topic: versions

    script:
    """
    ls *.bam > ${group}.bamlist
    n=\$(wc -l < ${group}.bamlist)
    minind=\$(( (n * 3 + 3) / 4 ))
    zcat ${mafs} | tail -n +2 | cut -f1,2 > ${group}.${chr}.sites # pigz might be installed but not worth the hassle imo
    if [ -s ${group}.${chr}.sites ]; then
        samtools mpileup -b ${group}.bamlist -l ${group}.${chr}.sites -r ${chr} -q 0 -Q 0 --ff UNMAP,DUP -d 0 \\
        | ngsParalog calcLR -infile - -outfile ${group}.${chr}.lr -minQ 20 -minind \$minind -mincov 1
    else
        touch ${group}.${chr}.lr
    fi
    """
}
