# QC rules. The {stage} wildcard distinguishes assembly states:
#   - initial: hifiasm output → standardize → gfa_to_fasta_initial
#   - decontaminated: post-blobtoolkit filtering
# 
# Genomescope2 + jellyfish operate on reads, so they're stage-agnostic and
# remain bound to read inputs.

wildcard_constraints:
    stage=r"initial|decontaminated",


rule assembly_stats:
    input:
        fa="results/{species}/assembly/{stage}/{role}/{species}.fa"
    output:
        stats="results/{species}/qc/assembly_stats/{stage}/{role}.tsv"
    log:
        "logs/assembly_stats/{species}_{stage}_{role}.log"
    conda:
        "../../envs/assembly_stats.yaml"
    shell:
        r"""
        set -euo pipefail

        mkdir -p results/{wildcards.species}/qc/assembly_stats/{wildcards.stage} logs/assembly_stats

        assembly-stats {input.fa} > {output.stats} 2> {log}
        """


rule compleasm:
    input:
        fa="results/{species}/assembly/{stage}/{role}/{species}.fa"
    output:
        summary="results/{species}/qc/compleasm/{stage}/{role}/summary.txt"
    log:
        "logs/compleasm/{species}_{stage}_{role}.log"
    threads: 16
    conda:
        "../../envs/compleasm.yaml"
    params:
        outdir="results/{species}/qc/compleasm/{stage}/{role}",
        lineage=config["compleasm"]["lineage"],
        library_path=config["compleasm"].get("library_path", "resources/compleasm_lineages")
    shell:
        r"""
        set -euo pipefail

        mkdir -p {params.outdir} logs/compleasm

        compleasm run \
            -a {input.fa} \
            -o {params.outdir} \
            -l {params.lineage} \
            -L {params.library_path} \
            -t {threads} \
            > {log} 2>&1
        """


# Read-based QC (stage-agnostic) ---------------------------------------------

rule jellyfish_count_genomescope:
    input:
        reads=get_fastqs
    output:
        jf="results/{species}/qc/read/genomescope2/jellyfish/{species}.jf"
    params:
        k=lambda wc: int(species_df.loc[wc.species, "k"]),
        hash_size=config["genomescope2"].get("hash_size", 20000000000)
    threads:
        config["genomescope2"].get("threads", 16)
    log:
        "logs/genomescope2/jellyfish_count/{species}.log"
    conda:
        "../../envs/genomescope2.yaml"
    shell:
        r"""
        set -euo pipefail

        mkdir -p \
          results/{wildcards.species}/qc/read/genomescope2/jellyfish \
          logs/genomescope2/jellyfish_count

        jellyfish count \
          -C \
          -m {params.k} \
          -s {params.hash_size} \
          -t {threads} \
          -o {output.jf} \
          <(zcat {input.reads}) \
          > {log} 2>&1
        """


rule jellyfish_histo_genomescope:
    input:
        jf="results/{species}/qc/read/genomescope2/jellyfish/{species}.jf"
    output:
        histo="results/{species}/qc/read/genomescope2/jellyfish/{species}.histo"
    threads:
        config["genomescope2"].get("threads", 16)
    log:
        "logs/genomescope2/jellyfish_histo/{species}.log"
    conda:
        "../../envs/genomescope2.yaml"
    shell:
        r"""
        set -euo pipefail

        mkdir -p logs/genomescope2/jellyfish_histo

        jellyfish histo \
          -t {threads} \
          {input.jf} \
          > {output.histo} 2> {log}
        """


rule genomescope2_initial:
    input:
        histo="results/{species}/qc/read/genomescope2/jellyfish/{species}.histo"
    output:
        summary="results/{species}/qc/read/genomescope2/model/summary.txt"
    params:
        k=lambda wc: int(species_df.loc[wc.species, "k"]),
        outdir="results/{species}/qc/read/genomescope2/model"
    log:
        "logs/genomescope2/model/{species}.log"
    conda:
        "../../envs/genomescope2.yaml"
    shell:
        r"""
        set -euo pipefail
        mkdir -p {params.outdir} logs/genomescope2/model
        genomescope2 -i {input.histo} -o {params.outdir} -k {params.k} > {log} 2>&1
        """


# Genome-mode completeness of the sequence each species was ANNOTATED from (the
# frozen {species}_chr.fa, frozen_chr_fasta() in annotation.smk), with one lineage
# for every species so monocots and eudicots are scored alike. Paired with the
# final gene models it gives the genes that are in the genome but not in the
# annotation: the control for presence/absence calls in the holocentricity gene
# scan. The lineage is a wildcard, so a second lineage can run beside the first.
rule compleasm_frozen:
    input:
        fa=lambda wc: frozen_chr_fasta(wc.species),
    output:
        summary="results/{species}/qc/compleasm/frozen/{lineage}/summary.txt",
    params:
        outdir="results/{species}/qc/compleasm/frozen/{lineage}",
        library_path=config["compleasm"].get("library_path", "resources/compleasm_lineages"),
    wildcard_constraints:
        species=r"[^/]+",
        lineage=r"[a-z]+_odb1[0-2]",
    threads: 32
    resources:
        mem_mb=128000,
    conda:
        "../../envs/compleasm.yaml"
    log:
        "logs/compleasm_frozen/{species}.{lineage}.log",
    shell:
        r"""
        set -euo pipefail
        # One BLAS/OpenMP thread per process. By default each of compleasm's worker processes reserves one buffer per
        # core of the node, and 7 of 28 runs (2026-12-15) died of memory errors: OpenBLAS allocation failures, fork
        # ENOMEM, MemoryError, miniprot exit -11.
        export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
        mkdir -p {params.outdir} "$(dirname {log})"
        compleasm run \
            -a {input.fa} \
            -o {params.outdir} \
            -l {wildcards.lineage} \
            -L {params.library_path} \
            -t {threads} \
            > {log} 2>&1
        """
