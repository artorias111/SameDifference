#!/usr/bin/env bash
# Checks the test profile outputs. Run from the repo root after both stages.
set -euo pipefail

out=results_test

for f in \
    $out/software_versions.tsv \
    $out/seqkit/seqkit_stats_trimmed.tsv \
    $out/bams/g1_1.clipped.bam \
    $out/depth/all.contig1.depthGlobal \
    $out/paralog/contig1.keep.sites \
    $out/saf/g1.contig1.saf.idx \
    $out/sfs/g1.contig1.sfs \
    $out/fst/g1.g2.contig1.fst.stats \
    $out/thetas/g1.contig1.win50k.pestPG \
    $out/beagle/all.contig1.beagle.gz \
    $out/pca/all.cov
do
    [ -s $f ] || { echo "missing or empty: $f"; exit 1; }
done

rows=$(wc -l < $out/pca/all.cov)
[ $rows -eq 8 ] || { echo "expected 8 fish in all.cov, got $rows"; exit 1; }

echo "F_ST g1 vs g2 (unweighted, weighted)"
cat $out/fst/g1.g2.*.fst.stats

echo "Paralog sites flagged"
wc -l $out/paralog/*.paralog.tsv

# fish 1-4 are g1, 5-8 are g2: covariance should be higher within groups than between
awk '{for (i = 1; i <= NF; i++) if (i != NR) {
        if ((NR <= 4) == (i <= 4)) {w += $i; nw++} else {b += $i; nb++}}}
    END {print "mean covariance within", w / nw, "between", b / nb; exit !(w / nw > b / nb)}' $out/pca/all.cov

echo "all checks passed"
