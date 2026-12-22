#!/usr/bin/env python3
# Simulated reads for the test profile: 8 fish, 2 groups, ~6x, one collapsed duplicate on contig1.
# Run from the repo root: python3 tests/make_test_data.py
import gzip
import random

random.seed(11)

REF = "tests/data/test_ref.fa"
GROUPS = {"g1": ["g1_1", "g1_2", "g1_3", "g1_4"], "g2": ["g2_1", "g2_2", "g2_3", "g2_4"]}
READ_LEN = 150
DEPTH = 6
SNP_RATE = 0.005
ERROR_RATE = 0.001
DUP = ("contig1", 50000, 53000)
DUP_DIVERGENCE = 0.02
ADAPTER_1 = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA"
ADAPTER_2 = "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT"
COMPLEMENT = str.maketrans("ACGT", "TGCA")


def read_fasta(path):
    seqs = {}
    for line in open(path):
        if line.startswith(">"):
            name = line[1:].split()[0]
            seqs[name] = []
        else:
            seqs[name].append(line.strip().upper())
    return {name: "".join(parts) for name, parts in seqs.items()}


def other_base(base):
    return random.choice([b for b in "ACGT" if b != base])


def clamp(freq):
    return min(max(freq, 0), 1)


def pick_snps(ref):
    snps = []
    for chrom, seq in ref.items():
        for pos, base in enumerate(seq):
            if random.random() < SNP_RATE:
                freq = random.uniform(0.1, 0.9)
                freqs = {group: clamp(random.gauss(freq, 0.25)) for group in GROUPS}
                snps.append((chrom, pos, other_base(base), freqs))
    return snps


def make_haplotype(ref, snps, group):
    hap = {chrom: list(seq) for chrom, seq in ref.items()}
    for chrom, pos, alt, freqs in snps:
        if random.random() < freqs[group]:
            hap[chrom][pos] = alt
    return {chrom: "".join(seq) for chrom, seq in hap.items()}


def add_errors(seq):
    return "".join(other_base(b) if random.random() < ERROR_RATE else b for b in seq)


def sequence_pair(source):
    size = min(max(int(random.gauss(350, 80)), 100), len(source))
    start = random.randint(0, len(source) - size)
    frag = source[start:start + size]
    if random.random() < 0.5:
        frag = frag.translate(COMPLEMENT)[::-1]
    r1 = (frag + ADAPTER_1).ljust(READ_LEN, "G")[:READ_LEN]
    r2 = (frag.translate(COMPLEMENT)[::-1] + ADAPTER_2).ljust(READ_LEN, "G")[:READ_LEN]
    return add_errors(r1), add_errors(r2)


def simulate_fish(ref, snps, group, dup_copy):
    pairs = []
    for hap in [make_haplotype(ref, snps, group) for _ in range(2)]:
        for source in list(hap.values()) + [dup_copy]:
            n_pairs = int(len(source) * DEPTH / 2 / (2 * READ_LEN))
            pairs += [sequence_pair(source) for _ in range(n_pairs)]
    pairs += random.sample(pairs, len(pairs) // 20)
    random.shuffle(pairs)
    return pairs


def write_fastq(path, sample, reads, mate):
    with open(path, "wb") as raw, gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as out:
        for i, seq in enumerate(reads):
            name = f"@SIM:1:{sample}:1:1101:{1000 + i}:{1000 + i} {mate}:N:0:ACGT"
            out.write(f"{name}\n{seq}\n+\n{'?' * len(seq)}\n".encode())


ref = read_fasta(REF)
snps = pick_snps(ref)

chrom, start, end = DUP
dup_copy = "".join(other_base(b) if random.random() < DUP_DIVERGENCE else b for b in ref[chrom][start:end])

for group, samples in GROUPS.items():
    for sample in samples:
        pairs = simulate_fish(ref, snps, group, dup_copy)
        write_fastq(f"tests/data/{sample}_R1.fastq.gz", sample, [p[0] for p in pairs], 1)
        write_fastq(f"tests/data/{sample}_R2.fastq.gz", sample, [p[1] for p in pairs], 2)
        print(sample, len(pairs), "pairs")
