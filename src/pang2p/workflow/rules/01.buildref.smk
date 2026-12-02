import csv
from pathlib import Path

BUILDREF_CFG = config.get("buildref", {})
NCHROMS = BUILDREF_CFG.get("n_chroms", 1)
G_SIZE = BUILDREF_CFG.get("g_size", 1)
K = BUILDREF_CFG.get("k", 31)
MIN_LEN = BUILDREF_CFG.get("min_len", 100)
MAX_GAP = BUILDREF_CFG.get("max_gap", 50)
MIN_SEQ_ID = BUILDREF_CFG.get("min_seq_id", 0.9)
MIN_COV = BUILDREF_CFG.get("min_cov", 0.8)
COV_MODE = BUILDREF_CFG.get("cov_mode", 1)
PAN_K = BUILDREF_CFG.get("pan_k", 51)
SKIP_K = BUILDREF_CFG.get("skip_k", 5)
MIN_K_COUNT = BUILDREF_CFG.get("min_k_count", 2)

THREADS = int(config.get("threads", 4))
MEM_GB = int(config.get("mem_gb", 4))
MEM_MB = int(config.get("mem_mb", MEM_GB * 1024))
XMX_GB = max(1, MEM_GB - 1) if MEM_GB > 1 else 1

def load_genomes_map(csv_path: str | Path) -> dict[str, str]:
    genome_to_fasta: dict[str, str] = {}
    with Path(csv_path).open(newline="") as fh:
        reader = csv.DictReader(fh)
        for row in reader:
            gid = (row.get("id") or "").strip()
            gpath = (row.get("path") or "").strip()
            if gid and gpath:
                genome_to_fasta[gid] = gpath
    if not genome_to_fasta:
        raise ValueError(f"No genomes found in {csv_path}")
    return genome_to_fasta

GENOMES = load_genomes_map(config["genomes"])
GENOME_IDS = list(GENOMES.keys())

localrules:
    BuildRef_complete,
    BuildRef_PanBlocks_count,
    BuildRef_PanBlocks_combine,
    BuildRef_PanBlocks_extract_kmers,
    BuildRef_PanBlocks_format_intervals,
    BuildRef_PanBlocks_make_intervals,
    BuildRef_SingleCopy_cluster_sort,
    BuildRef_SingleCopy_cluster_complete,
    BuildRef_SingleCopy_representatives,
    BuildRef_SingleCopy_complete,
    BuildRef_SingleCopy_index,
    BuildRef_SingleCopy_combine,
    BuildRef_SingleCopy_extract_fasta,
    BuildRef_SingleCopy_extract_bed,
    BuildRef_Genome_mask_index,
    BuildRef_Genome_index,
    BuildRef_Genome_symlink,

rule BuildRef_complete:
    input:
        "00.buildref/03.panblocks/Pan_blocks.fasta",
        "00.buildref/03.panblocks/Pan_count_blocks.tsv"
    output:
        "00.buildref/03.panblocks/.done"
    log:
        "logs/00.buildref/03.panblocks/complete_panblocks.log"
    benchmark:
        "benchmarks/00.buildref/03.panblocks/complete_panblocks.tsv"
    shell:
        r"""
        touch {output}
        """

rule BuildRef_PanBlocks_count:
    input:
        "00.buildref/03.panblocks/Pan_blocks.fasta"
    output:
        "00.buildref/03.panblocks/Pan_count_blocks.tsv"
    log:
        "logs/00.buildref/03.panblocks/count_blocks.log"
    benchmark:
        "benchmarks/00.buildref/03.panblocks/count_blocks.tsv"
    shell:
        r"""
        awk '
        /^>/ {{
            key = substr($1, 2)
            sub(/::.*/, "", key)
            sub(/_[0-9]+$/, "", key)
            count[key]++
        }}

        END {{
            for (k in count)
                print k "\t" count[k]
        }}
        ' {input} \
        | sort \
        > {output}
        """
rule BuildRef_PanBlocks_combine:
    input:
        expand(
            "00.buildref/03.panblocks/{genome}_sc_blocks.fasta",
            genome=GENOME_IDS
        )
    output:
        "00.buildref/03.panblocks/Pan_blocks.fasta"
    log:
        "logs/03.panblocks/combine_blocks.log"
    benchmark:
        "benchmarks/03.panblocks/combine_blocks.tsv"
    shell:
        """
        cat {input} > {output}
        """

rule BuildRef_PanBlocks_extract_kmers:
    input:
        fasta="00.buildref/01.single_copy/{genome}.fasta",
        bed="00.buildref/03.panblocks/{genome}_interval_formatted.bed"
    output:
        "00.buildref/03.panblocks/{genome}_sc_blocks.fasta"
    conda:
        ENV_DIR / "env.yaml"
    log:
        "logs/00.buildref/03.panblocks/extract_kmers/{genome}.log"
    benchmark:
        "benchmarks/00.buildref/03.panblocks/extract_kmers/{genome}.tsv"
    shell:
        r"""
        cut -f1-4 {input.bed} \
        | bedtools getfasta \
            -name \
            -fi {input.fasta} \
            -bed /dev/stdin \
            -fo {output}
        """

rule BuildRef_PanBlocks_format_intervals:
    input:
        "00.buildref/03.panblocks/{genome}_intervals.bed"
    output:
        "00.buildref/03.panblocks/{genome}_interval_formatted.bed"
    conda:
        ENV_DIR / "env.yaml"
    params:
        script=SCRIPTS_DIR / "reformat_kmer.py"
    log:
        "logs/00.buildref/03.panblocks/format_intervals/{genome}.log"
    benchmark:
        "benchmarks/00.buildref/03.panblocks/format_intervals/{genome}.tsv"
    shell:
        r"""
        set -euo pipefail

        python {params.script} {input} {output}
        """

rule BuildRef_PanBlocks_make_intervals:
    input:
        "00.buildref/03.panblocks/{genome}.tsv"
    output:
        temp("00.buildref/03.panblocks/{genome}_intervals.bed")
    conda:
        ENV_DIR / "env.yaml"
    params:
        kmer_size=PAN_K,
        step_size=SKIP_K
    log:
        "logs/00.buildref/03.panblocks/make_intervals/{genome}.log"
    benchmark:
        "benchmarks/00.buildref/03.panblocks/make_intervals/{genome}.tsv"
    shell:
        r"""
        set -euo pipefail

        bedtools makewindows \
            -b {input} \
            -w {params.kmer_size} \
            -s {params.step_size} \
            -i src \
        | awk 'BEGIN{{OFS="\t"}} {{print $1,$2,$3,$4,($3-$2)}}' \
        | awk '$5=={params.kmer_size}' \
        | cut -f1-4 > {output}
        """

rule BuildRef_SingleCopy_cluster_sort:
    input:
        "00.buildref/02.clustering/pan_cluster_bed_rep.txt"
    output:
        "00.buildref/03.panblocks/{genome}.tsv"
    log:
        "logs/00.buildref/03.panblocks/split_and_sort_pan_clusters/{genome}.log"
    benchmark:
        "benchmarks/00.buildref/03.panblocks/split_and_sort_pan_clusters/{genome}.tsv"
    shell:
        r"""
        mkdir -p $(dirname {output})

        tail -n +2 {input} |
        grep -v 'scaffold' |
        awk -F'\t' -v grp="{wildcards.genome}" '$5 == grp' |
        sort -k1,1 -k2,2n \
        > {output}
        """

rule BuildRef_SingleCopy_cluster_complete:
    input:
        members="00.buildref/02.clustering/pan_cluster_all_member.txt",
        reps="00.buildref/02.clustering/pan_cluster_mmseq_rep.txt",
        bed="00.buildref/02.clustering/pan_cluster_bed_rep.txt"
    output:
        "00.buildref/02.clustering/.done"
    log:
        "logs/00.buildref/02.clustering/clustering_complete.log"
    benchmark:
        "benchmarks/00.buildref/02.clustering/clustering_complete.tsv"
    shell:
        "touch {output}"


rule BuildRef_SingleCopy_representatives:
    input:
        clusters="00.buildref/02.clustering/clusters.tsv",
        fai="00.buildref/01.single_copy/single_copy.fa.fai"
    output:
        members="00.buildref/02.clustering/pan_cluster_all_member.txt",
        reps="00.buildref/02.clustering/pan_cluster_mmseq_rep.txt",
        bed="00.buildref/02.clustering/pan_cluster_bed_rep.txt"
    conda:
        ENV_DIR / "env.yaml"
    params:
        script=SCRIPTS_DIR / "cluster_representatives.R",
    log:
        "logs/00.buildref/02.clustering/get_cluster_representatives.log"
    benchmark:
        "benchmarks/00.buildref/02.clustering/get_cluster_representatives.tsv"
    shell:
        r"""
        Rscript {params.script} \
            --clusters {input.clusters} \
            --fai {input.fai} \
            --outdir $(dirname {output.members})
        """

rule BuildRef_SingleCopy_cluster:
    input:
        "00.buildref/02.clustering/single_copy.db",
        "00.buildref/02.clustering/tmp"
    output:
        "00.buildref/02.clustering/clusters.tsv"
    conda:
        ENV_DIR / "env.yaml"
    params:
        prefix = "00.buildref/02.clustering/clusters",
        min_seq_id = MIN_SEQ_ID,
        min_coverage = MIN_COV,
        coverage_mode = COV_MODE
    resources:
        mem_mb=MEM_MB,
    threads:
        THREADS
    log:
        "logs/00.buildref/02.clustering/mmseqs_clustering.log"
    benchmark:
        "benchmarks/00.buildref/02.clustering/mmseqs_clustering.tsv"
    shell:
        r"""
            (
                rm -rf {input[1]} {params.prefix}.*
                mmseqs cluster --threads {threads} {input[0]} {params.prefix} {input[1]} --min-seq-id {params.min_seq_id} -c {params.min_coverage} --cov-mode {params.coverage_mode}
                mmseqs createtsv --threads {threads} {input[0]} {input[0]} {params.prefix} {output}
            ) > {log} 2>&1
        """

rule BuildRef_SingleCopy_createdb:
    input:
        "00.buildref/01.single_copy/single_copy.fa"
    output:
        "00.buildref/02.clustering/single_copy.db",
        temp(directory("00.buildref/02.clustering/tmp"))
    conda:
        ENV_DIR / "env.yaml"
    threads:
        THREADS
    resources:
        mem_mb=MEM_MB,
    log:
        "logs/00.buildref/02.clustering/mmseqs_createdb.log"
    benchmark:
        "benchmarks/00.buildref/02.clustering/mmseqs_createdb.tsv"
    shell:
        r"""
            (
                mkdir -p {output[1]}
                mmseqs createdb {input} {output[0]} --threads {threads} > {log} 2>&1
            ) > {log} 2>&1
        """

rule BuildRef_SingleCopy_complete:
    input:
        "00.buildref/01.single_copy/single_copy.fa",
        "00.buildref/01.single_copy/single_copy.fa.fai"
    output:
        "00.buildref/01.single_copy/.done"
    log:
        "logs/00.buildref/01.single_copy/complete_single_copy.log"
    benchmark:
        "benchmarks/00.buildref/01.single_copy/complete_single_copy.tsv"
    shell:
        "touch {output}"


rule BuildRef_SingleCopy_index:
    input:
        "00.buildref/01.single_copy/single_copy.fa"
    output:
        "00.buildref/01.single_copy/single_copy.fa.fai"
    conda:
        ENV_DIR / "env.yaml"
    log:
        "logs/00.buildref/01.single_copy/index_single_copy_fasta.log"
    benchmark:
        "benchmarks/00.buildref/01.single_copy/index_single_copy_fasta.tsv"
    shell:
        r"""
        samtools faidx {input}
        """

rule BuildRef_SingleCopy_combine:
    input:
        expand("00.buildref/01.single_copy/{genome}.single_copy.fa", genome=GENOME_IDS)
    output:
        "00.buildref/01.single_copy/single_copy.fa"
    log:
        "logs/00.buildref/01.single_copy/concat_single_copy_regions.log"
    benchmark:
        "benchmarks/00.buildref/01.single_copy/concat_single_copy_regions.tsv"
    shell:
        r"""
        cat {input} > {output}
        """

rule BuildRef_SingleCopy_extract_fasta:
    input:
        bed="00.buildref/01.single_copy/{genome}.noGaps.bed",
        fa="00.buildref/01.single_copy/{genome}.fasta"
    output:
        fa="00.buildref/01.single_copy/{genome}.single_copy.fa",
        bed="00.buildref/01.single_copy/{genome}.single_copy.bed"
    params:
        minlen=MIN_LEN,
        mergegap=MAX_GAP
    conda:
        ENV_DIR / "env.yaml"
    log:
        "logs/00.buildref/01.single_copy/extract_single_copy_regions/{genome}.log"
    benchmark:
        "benchmarks/00.buildref/01.single_copy/extract_single_copy_regions/{genome}.tsv"
    shell:
        r"""
            (
            awk -v minlen={params.minlen} '$3-$2 >= minlen' {input.bed} | bedtools merge -d {params.mergegap} > {output.bed}
            awk -v name={wildcards.genome} '{{print $0"\t"name"|"$1":"$2+1"-"$3}}' {output.bed} \
                | bedtools getfasta -bed - -fi {input.fa} -fo /dev/stdout -name \
                | sed 's/::.*$//' > {output.fa}
        ) > {log} 2>&1
        """

rule BuildRef_SingleCopy_extract_bed:
    input:
        fasta="00.buildref/01.single_copy/{genome}.masked.fa",
        fai="00.buildref/01.single_copy/{genome}.masked.fa.fai"
    output:
        bed="00.buildref/01.single_copy/{genome}.noGaps.bed",
        bit=temp("00.buildref/01.single_copy/{genome}.masked.bit"),
        gaps_bed=temp("00.buildref/01.single_copy/{genome}.masked_gaps.bed"),
        genome_tmp=temp("00.buildref/01.single_copy/{genome}.masked.genome.tmp"),
    conda:
        ENV_DIR / "env.yaml"
    log:
        "logs/00.buildref/01.single_copy/extract_unmasked_regions/{genome}.log"
    benchmark:
        "benchmarks/00.buildref/01.single_copy/extract_unmasked_regions/{genome}.tsv"
    shell:
        r"""
            (
        # Create FASTA index file
        samtools faidx {input.fasta}

        # Convert fasta to twoBit
        faToTwoBit -long {input.fasta} {output.bit}

        # Get gaps in BED format
        twoBitInfo -nBed {output.bit} {output.gaps_bed}

        # Prepare genome file
        cut -f1,2 {input.fai} > {output.genome_tmp}

        # Find non-gap regions as final BED output
        bedtools complement -g {output.genome_tmp} -i {output.gaps_bed} > {output.bed}
        ) > {log} 2>&1
        """

rule BuildRef_Genome_mask_index:
    input:
        "00.buildref/01.single_copy/{genome}.masked.fa"
    output:
        temp("00.buildref/01.single_copy/{genome}.masked.fa.fai")
    conda:
        ENV_DIR / "env.yaml"
    log:
        "logs/00.buildref/01.single_copy/index_masked_genome/{genome}.log"
    benchmark:
        "benchmarks/00.buildref/01.single_copy/index_masked_genome/{genome}.tsv"
    shell:
        "samtools faidx {input}"

rule BuildRef_Genome_mask:
    input:
        "00.buildref/01.single_copy/{genome}.fasta",
        "00.buildref/01.single_copy/{genome}.kmerCount.txt"
    output:
        temp("00.buildref/01.single_copy/{genome}.masked.fa"),
        temp("00.buildref/01.single_copy/{genome}.masked.bbduk.out")
    resources:
        mem_mb=MEM_MB,
        memory=MEM_GB,
    threads:
        THREADS
    params:
        kmer_size=K,
        xmx_gb=XMX_GB,
    log:
        "logs/01.single_copy/mask_genome/{genome}.log"
    conda:
        ENV_DIR / "env.yaml"
    benchmark:
        "benchmarks/01.single_copy/mask_genome/{genome}.tsv"
    shell:
        "bbduk.sh kmask='N' k={params.kmer_size} -Xmx{params.xmx_gb}G in={input[0]} ref={input[1]} \
         out={output[0]} t={threads} > {output[1]} 2> {log}"


rule BuildRef_Genome_count_kmers:
    input:
        "00.buildref/01.single_copy/{genome}.fasta",
        "00.buildref/01.single_copy/{genome}.fasta.fai"
    output:
        temp("00.buildref/01.single_copy/{genome}.kmerCount.txt")
    conda:
        ENV_DIR / "env.yaml"
    log:
        "logs/00.buildref/01.single_copy/count_kmer/{genome}.log"
    resources:
        mem_mb=MEM_MB,
        memory=MEM_GB,
    threads:
        THREADS
    params:
        mincount=MIN_K_COUNT,
        kmer_size=K,
        xmx_gb=XMX_GB,
    benchmark:
        "benchmarks/00.buildref/01.single_copy/count_kmer/{genome}.tsv"
    shell:
        "kmercountexact.sh -Xmx{params.xmx_gb}G mincount={params.mincount} in={input[0]} \
         out={output} k={params.kmer_size} t={threads} 2> {log}"

rule BuildRef_Genome_index:
    input:
        "00.buildref/01.single_copy/{genome}.fasta"
    output:
        "00.buildref/01.single_copy/{genome}.fasta.fai"
    conda:
        ENV_DIR / "env.yaml"
    log:
        "logs/00.buildref/01.single_copy/genome_index/{genome}.log"
    benchmark:
        "benchmarks/00.buildref/01.single_copy/genome_index/{genome}.tsv"
    shell:
        "samtools faidx {input}"

rule BuildRef_Genome_symlink:
    input:
        lambda wc: GENOMES[wc.genome],
    output:
        "00.buildref/01.single_copy/{genome}.fasta"
    log:
        "logs/00.buildref/01.single_copy/copy_genome/{genome}.log"
    benchmark:
        "benchmarks/00.buildref/01.single_copy/copy_genome/{genome}.tsv"
    shell:
        "mkdir -p $(dirname {output}) && ln -sf {input:q} {output:q} 2>&1 | tee {log:q}"