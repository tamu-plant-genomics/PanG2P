import csv
from pathlib import Path

GENOTYPE_CFG = config.get("genotype", {})
LABEL = config.get("label") or GENOTYPE_CFG.get("label") or "default"
PAN_K = GENOTYPE_CFG.get("pan_k", 51)
SKIP_K = GENOTYPE_CFG.get("skip_k", 5)
K = config.get("buildref", {}).get("k", PAN_K)
SAMPLES_CSV = config.get("samples") or GENOTYPE_CFG.get("samples")

THREADS = int(config.get("threads", 4))
MEM_GB = int(config.get("mem_gb", 4))
MEM_MB = int(config.get("mem_mb", MEM_GB * 1024))
XMX_GB = max(1, MEM_GB - 1) if MEM_GB > 1 else 1

def load_samples_map(csv_path: str | Path | None) -> dict[str, list[str]]:
    if not csv_path:
        return {}
    sample_to_files: dict[str, list[str]] = {}
    with Path(csv_path).open(newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh)
        for row in reader:
            sid = (row.get("id") or "").strip()
            spath = (row.get("path") or "").strip()
            if sid and spath:
                sample_to_files.setdefault(sid, []).append(spath)
    return sample_to_files


SAMPLES = load_samples_map(SAMPLES_CSV)
SAMPLE_IDS = list(SAMPLES.keys())

def get_fq_files(wildcards):
    return SAMPLES[wildcards.sample]

localrules:
    Genotype_PanKmer_summarize_counts,
    Genotype_complete,
    Genotype_PanKmer_collect_counts,
    Genotype_PanKmer_make_intervals,
    Genotype_PanKmer_format_intervals,
    Genotype_PanKmer_extract_kmers,
    Genotype_PanKmer_combine,
    Genotype_PanKmer_count,
    Genotype_PanKmer_complete


rule Genotype_PanKmer_quantification:
    input:
        ref="00.buildref/03.pankmers/Pan_kmers.fasta",
        query=get_fq_files
    output:
        temp("01.genotype/{label}/{sample}/bbduk.tsv")
    conda:
        ENV_DIR / "env.yaml"
    log:
        "logs/01.genotype/{label}/bbduk_{sample}.log"
    params:
        kmer_size=PAN_K,
        xmx_gb=XMX_GB
    resources:
        mem_mb=MEM_MB,
        memory=MEM_GB,
    threads:
        THREADS
    benchmark:
        "benchmarks/01.genotype/{label}/bbduk_{sample}.tsv"
    shell:
        r"""(
            set -euo pipefail
            mkdir -p "$(dirname "{output}")"

            files=()
            for f in {input.query}; do
                case "$f" in
                    *.fq.gz|*.fastq.gz)
                        if [ ! -f "$f" ]; then
                            echo "ERROR: Missing input FASTQ inside container: $f" >&2
                            exit 1
                        fi
                        files+=("$f")
                        ;;
                    *)
                        echo "ERROR: Unsupported file extension: $f" >&2
                        exit 1
                        ;;
                esac
            done

            if [ "${{#files[@]}}" -eq 0 ]; then
                echo "ERROR: No FASTQ files provided for {wildcards.sample}" >&2
                exit 1
            fi

            gzip -ckd "${{files[@]}}" \
            | bbduk.sh \
                -Xmx{params.xmx_gb}G \
                -k={params.kmer_size} \
                overwrite=t \
                int=f \
                ref={input.ref} \
                in=stdin.fq \
                out=/dev/null \
                rpkm={output} \
                nzo=f \
                t={threads}
        ) > {log} 2>&1
        """

rule Genotype_PanKmer_summarize_counts:
    input:
        "01.genotype/{label}/{sample}/bbduk.tsv"
    output:
        "01.genotype/{label}/{sample}/count.tsv.gz"
    log:
        "logs/01.genotype/{label}/summarize_{sample}.log"
    benchmark:
        "benchmarks/01.genotype/{label}/summarize_{sample}.tsv"
    shell:
        r"""
        awk '
        BEGIN {{ OFS="\t" }}

        /^#/ {{ next }}

        {{
            if ($5 < 1)
                next

            key = $1
            sub(/::.*/, "", key)
            sub(/_[0-9]+$/, "", key)

            n[key]++
            sum[key] += $5
        }}

        END {{
            for (k in n)
                print k, n[k], sum[k]
        }}
        ' {input} \
        | sort \
        | gzip > {output}
        """

rule Genotype_PanKmer_collect_counts:
    input:
        count_files=expand(
            "01.genotype/{label}/{sample}/count.tsv.gz",
            label=[LABEL],
            sample=SAMPLE_IDS,
        ),
        pan_kmer_counts="00.buildref/03.pankmers/Pan_count_kmers.tsv",
    output:
        "01.genotype/{label}/overall_counts.tsv.gz",
        "01.genotype/{label}/overall_mapped_kmers.tsv.gz",
    params:
        script=SCRIPTS_DIR / "collect_kmer_counts.R",
        input_dir=f"01.genotype/{LABEL}/",
        output_dir=f"01.genotype/{LABEL}/",
    threads:
        THREADS
    conda:
        ENV_DIR / "env.yaml"
    log:
        "logs/01.genotype/{label}/collect_kmer_counts.log",
    benchmark:
        "benchmarks/01.genotype/{label}/collect_kmer_counts.tsv",
    shell:
        r"""
        Rscript {params.script} -i {params.input_dir} -p {input.pan_kmer_counts} -o {params.output_dir} -c {threads} > {log} 2>&1
        """

rule Genotype_PanKmer_normalize_counts:
    input:
        overall = "01.genotype/{label}/overall_counts.tsv.gz",
        mapped = "01.genotype/{label}/overall_mapped_kmers.tsv.gz"
    output:
        "01.genotype/{label}/final.genotype.tsv",
        "01.genotype/{label}/final.GAPIT.RData"
    params:
        script = SCRIPTS_DIR / "normalize_and_export.R",
        input_dir = "01.genotype/{label}/",
        output_prefix = "01.genotype/{label}/final"
    conda:
        ENV_DIR / "env.yaml"
    log:
        "logs/01.genotype/{label}/normalize_kmer_counts.log"
    benchmark:
        "benchmarks/01.genotype/{label}/normalize_kmer_counts.tsv"
    shell:
        r"""
        Rscript {params.script} --cm {input.mapped} --co {input.overall} -o {params.output_prefix} > {log} 2>&1
        """

rule Genotype_complete:
    input:
        "01.genotype/{label}/final.genotype.tsv",
        "01.genotype/{label}/final.GAPIT.RData"
    output:
        "01.genotype/{label}/.done"
    log:
        "logs/01.genotype/{label}/genotyping_complete.log"
    benchmark:
        "benchmarks/01.genotype/{label}/genotyping_complete.tsv"
    shell:
        "touch {output}"
