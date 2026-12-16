# Holocentricity gene scan: OrthoFinder v3 and GENESPACE on the scan's genome set, config/gene_scan.csv
# (scope: project doc claude/gene_scan_scope_2026-12-14.md, section 13; started by
# scripts/launchers/launch_gene_scan.sh). Everything lives under results/comparative/gene_scan/, so neither the
# all-species OrthoFinder (results/comparative/orthofinder/, comparative.smk) nor the Droseraceae GENESPACE
# (results/comparative/genespace/, synteny.smk) is touched.
#
# config/gene_scan.csv, one row per genome, in the order of the species tree:
#   transition, role, centromere   what the genome is in the scan (T2..T8; T1, Magnoliales, waits for its data)
#   of_regex    sequences whose genes go to OrthoFinder: one haplotype per species (hap1 of the phased Drosera).
#               A candidate loss is checked later against the whole assembly with miniprot, every haplotype and
#               the unplaced sequences included, so nothing on the other haplotypes is lost to the scan.
#   gs_regex, gs_ploidy   GENESPACE's chromosome set and ploidy; the seven Droseraceae/Nepenthes rows copy
#               config/genespace.csv (Nepenthes: dominant subgenome only, as there).
# config/gene_scan_species_tree.txt: the declared species tree, rooted between monocots and eudicots (orders after
# APG IV; Droseraceae from the MCMCtree dating trees). OrthoFinder gets it with -s in place of the STAG/STRIDE tree
# it would infer (the 28-species run rooted on D. scorpioides), in its second job started with -fst: with -fgt,
# OrthoFinder 3.1.5 ignores -s (rule scan_orthofinder says more).
#
# OrthoFinder runs as two whole-node jobs, for the reason comparative.smk gives (STRIDE's forked workers could not
# commit memory in one 120-thread job). GENESPACE runs its own OrthoFinder v2.5.5 with nCores = threads; 24 keeps
# its forked workers within one node's memory with 21 genomes.

import re as _re
import pandas as _pd

scan_df = _pd.read_csv("config/gene_scan.csv", dtype=str).fillna("").set_index("species_id", drop=False)
SCAN_SPECIES = list(scan_df.index)
SCAN = "results/comparative/gene_scan"
SCAN_TREE = "config/gene_scan_species_tree.txt"
SCAN_GS_REF = "Drosera_paradoxa"   # reference genome of GENESPACE's riparian plots
SCAN_SP_RE = "|".join(_re.escape(s) for s in SCAN_SPECIES)


def _scan(species, field):
    return str(scan_df.loc[species, field]).strip()


rule scan_proteome:
    """One species' OrthoFinder input: genes on its of_regex sequences, longest protein per gene."""
    input:
        faa="results/{scan_sp}/annotation/final/{scan_sp}.final.proteins.fa",
        gff="results/{scan_sp}/annotation/final/{scan_sp}.final.gff3",
        script="workflow/scripts/comparative/scan_proteome.py",
    output:
        f"{SCAN}/orthofinder_input/{{scan_sp}}.fa",
    params:
        regex=lambda wc: _scan(wc.scan_sp, "of_regex"),
    wildcard_constraints:
        scan_sp=SCAN_SP_RE,
    log:
        "logs/gene_scan/proteome/{scan_sp}.log",
    shell:
        "python3 {input.script} --faa {input.faa} --gff {input.gff} --regex '{params.regex}' --out {output} > {log} 2>&1"


rule scan_orthofinder_trees:
    """OrthoFinder v3 up to the gene trees (as orthofinder_trees in comparative.smk)."""
    input:
        faas=expand(f"{SCAN}/orthofinder_input/{{sp}}.fa", sp=SCAN_SPECIES),
    output:
        trees=directory(f"{SCAN}/orthofinder/Results_scan_trees"),
    params:
        indir=f"{SCAN}/orthofinder_input",
        outdir=f"{SCAN}/orthofinder",
        name="scan_trees",
        n=len(SCAN_SPECIES),
    conda:
        "../envs/orthofinder.yaml"
    threads: 120
    resources:
        mem_mb=900000,
        runtime=5760,
    log:
        "logs/gene_scan/orthofinder_trees.log",
    shell:
        r"""
        set -euo pipefail
        mkdir -p "$(dirname {log})"
        (hostname; date; grep -E '^(MemTotal|MemAvailable|CommitLimit|Committed_AS)' /proc/meminfo) \
            > "$(dirname {log})/node_memory_trees.txt"
        # the input folder must hold the scan's proteomes and nothing else
        N=$(ls "{params.indir}"/*.fa | wc -l)
        [ "$N" -eq {params.n} ] || {{ echo "{params.indir} holds $N proteomes, not {params.n}" > "{log}"; exit 1; }}
        # OrthoFinder v3 refuses an -o dir that already exists; this one holds the scan's OrthoFinder run only.
        rm -rf "{params.outdir}"
        orthofinder -f "{params.indir}" \
            -t {threads} -a 4 -ogt \
            -o "{params.outdir}" -n "{params.name}" \
            > "{log}" 2>&1
        grep -q "stopped after gene tree" "{log}" \
            && grep -q "^WorkingDirectory_Trees: " "{output.trees}/Log.txt" \
            && [ -s "{output.trees}/WorkingDirectory/SpeciesTree_unrooted_ids.txt" ] \
            || {{ echo "OrthoFinder did not get to the end of the gene trees: see {log}" >&2; exit 1; }}
        echo "=== orthofinder trees done ===" >> "{log}"
        """


rule scan_orthofinder:
    """OrthoFinder v3 from the gene trees with the declared species tree (-s): rooted gene trees, orthologues,
    HOGs and all result files in Results_scan/. Started with -fst (from the gene trees, with a species tree), not
    -fgt: with -fgt, OrthoFinder 3.1.5 ignores -s, takes its own unrooted STAG tree as the rooted species tree,
    skips STRIDE, and still logs "OrthoFinder run completed". That happened to this rule's first run (2026-12-15:
    HOGs on a tree whose top was a three-way split at D. binata; found by scan_events.py's tree check on
    2026-12-16) and was reproduced on OrthoFinder's example data, where -fst with -s gave the same orthogroups,
    HOGs at every node, orthologue pairs and duplication events as a run from the FASTA files with -s.
    The job fails unless the rooted species tree OrthoFinder wrote has the declared tree's clades
    (check_species_tree.py). There is no fallback to OrthoFinder's own tree: the scan's branch events need the
    declared root."""
    input:
        trees=f"{SCAN}/orthofinder/Results_scan_trees",
        tree=SCAN_TREE,
        check="workflow/scripts/comparative/check_species_tree.py",
    output:
        orthogroups=f"{SCAN}/orthofinder/Results_scan/Orthogroups/Orthogroups.tsv",
    params:
        resdir=f"{SCAN}/orthofinder/Results_scan",
        name="scan",
    conda:
        "../envs/orthofinder.yaml"
    threads: 4
    resources:
        mem_mb=900000,
        runtime=2880,
    log:
        "logs/gene_scan/orthofinder.log",
    shell:
        r"""
        set -euo pipefail
        mkdir -p "$(dirname {log})"
        (hostname; date; grep -E '^(MemTotal|MemAvailable|CommitLimit|Committed_AS)' /proc/meminfo) \
            > "$(dirname {log})/node_memory.txt"
        # an earlier attempt's results must go: OrthoFinder would write Results_scan_1 next to them
        rm -rf "{params.resdir}"
        # OrthoFinder exits 0 even when it fails, so its own completion line and the tree check decide
        orthofinder -fst "{input.trees}" -s "{input.tree}" \
            -t {threads} -a {threads} -n "{params.name}" \
            > "{log}" 2>&1 || true
        grep -q "OrthoFinder run completed" "{params.resdir}/Log.txt" 2> /dev/null \
            || {{ echo "OrthoFinder did not complete: see {log}" >&2; exit 1; }}
        python3 "{input.check}" "{input.tree}" "{params.resdir}/Species_Tree/SpeciesTree_rooted_node_labels.txt" \
            >> "{log}" 2>&1 \
            || {{ echo "OrthoFinder's rooted species tree is not the declared tree: see the end of {log}" >&2; exit 1; }}
        echo "=== orthofinder done with the declared species tree ({input.tree}), clades checked ===" >> "{log}"
        """


rule scan_genespace_prep:
    """One chromosome set per genome (gs_regex) -> GENESPACE bed/ + peptide/, as genespace_prep in synteny.smk:
    the bed and the peptides come from the same GFF3 subset, so their ids match."""
    input:
        gff="results/{scan_sp}/annotation/final/{scan_sp}.final.gff3",
        genome=lambda wc: frozen_chr_fasta(wc.scan_sp),
    output:
        bed=f"{SCAN}/genespace/bed/{{scan_sp}}.bed",
        pep=f"{SCAN}/genespace/peptide/{{scan_sp}}.fa",
        gff=temp(f"{SCAN}/genespace/tmp/{{scan_sp}}.haploid.gff3"),
    params:
        chr_regex=lambda wc: _scan(wc.scan_sp, "gs_regex"),
    wildcard_constraints:
        scan_sp=SCAN_SP_RE,
    log:
        "logs/gene_scan/genespace_prep/{scan_sp}.log",
    shell:
        r"""
        set -euo pipefail
        mkdir -p "$(dirname {output.bed})" "$(dirname {output.pep})" \
                 "$(dirname {output.gff})" "$(dirname {log})"
        module load genespace 2>/dev/null || true
        awk -F'\t' -v re='{params.chr_regex}' \
            '/^#/ {{print; next}} $1 ~ re' "{input.gff}" > "{output.gff}"
        echo "=== {wildcards.scan_sp} regex={params.chr_regex} ===" > "{log}"
        echo "sequences kept: $(awk -F'\t' '/^#/ {{next}} {{print $1}}' "{output.gff}" | sort -u | tr '\n' ' ')" >> "{log}"
        gffread "{output.gff}" --bed -o - 2>> "{log}" | cut -f1-4 > "{output.bed}"
        # gffread writes '.' for stop codons and they break DIAMOND
        gffread "{output.gff}" -g "{input.genome}" -y - 2>> "{log}" \
            | awk '/^>/ {{print; next}} {{gsub(/\./, ""); print}}' > "{output.pep}"
        NB=$(wc -l < "{output.bed}"); NP=$(grep -c '^>' "{output.pep}")
        echo "bed entries: $NB | peptides: $NP" >> "{log}"
        [ "$NB" -eq "$NP" ] && [ "$NB" -gt 0 ] || {{ echo "ERROR: bed/peptide counts $NB / $NP" >> "{log}"; exit 1; }}
        """


rule scan_genespace_run:
    """GENESPACE v1.3.1 (module) over the scan's genomes, in its own working directory
    (results/comparative/gene_scan/genespace: bed/, peptide/, then GENESPACE's orthofinder/, syntenicHits/,
    results/, riparian/, pangenes/ and the riparian PDFs). run_genespace_scan.R: run_genespace.R (the Droseraceae
    run's script, unchanged) with each riparian plot and pan-gene set made in a child process, so that one that
    crashes is skipped and listed instead of stopping the run: step 7 crashed (segfault in dbscan::frNN) at the
    riparian plots with Oryza_sativa as reference in both attempts of round 2 (2026-12-15). Skipped steps:
    genespace.done, the last line of the log and skipped_steps.txt in the working directory.
    The module is loaded by genespace_env.sh, which first sets up the module command: a Slurm job's shell may not
    have it, and "module load genespace" failed in both attempts of the first run (2026-12-15)."""
    input:
        beds=expand(f"{SCAN}/genespace/bed/{{sp}}.bed", sp=SCAN_SPECIES),
        peps=expand(f"{SCAN}/genespace/peptide/{{sp}}.fa", sp=SCAN_SPECIES),
        script="workflow/scripts/comparative/run_genespace_scan.R",
        env="workflow/scripts/comparative/genespace_env.sh",
    output:
        done=f"{SCAN}/genespace/genespace.done",
    params:
        wd=f"{SCAN}/genespace",
        mcscanx=config.get("synteny", {}).get("path2mcscanx", ""),
        ids=",".join(SCAN_SPECIES),
        ref=SCAN_GS_REF,
        # positional with ids, as init_genespace reads them
        ploidy=",".join(str(int(_scan(sp, "gs_ploidy"))) for sp in SCAN_SPECIES),
    threads: 24
    resources:
        mem_mb=900000,
        runtime=5760,
    log:
        "logs/gene_scan/genespace.log",
    shell:
        r"""
        set -euo pipefail
        REPO_ROOT=$(pwd)
        LOG="$REPO_ROOT/{log}"; mkdir -p "$(dirname $LOG)"
        echo "=== genespace, gene scan, $(date) ===" > "$LOG"
        if . "{input.env}" >> "$LOG" 2>&1; then :; else
            echo "cannot load the genespace module (messages above)" >> "$LOG"; exit 1
        fi
        MCX="{params.mcscanx}"
        if [ -z "$MCX" ]; then
            MCX="${{MCSCANX_HOME:-}}"
            [ -z "$MCX" ] && MCX=$(dirname "$(command -v MCScanX 2>/dev/null || echo /nonexistent)")
        fi
        [ -d "$MCX" ] || {{ echo "MCScanX path not found: '$MCX' (set config synteny.path2mcscanx)" >> "$LOG"; exit 1; }}
        {{ echo "wd=$REPO_ROOT/{params.wd}"; echo "mcscanx=$MCX"
           echo "orthofinder=$(command -v orthofinder)"; echo "ref={params.ref} ids={params.ids} ploidy={params.ploidy}"; }} >> "$LOG"
        Rscript "{input.script}" "$REPO_ROOT/{params.wd}" "$MCX" {threads} "{params.ref}" "{params.ids}" "{params.ploidy}" >> "$LOG" 2>&1
        grep -q "=== genespace complete ===" "$LOG" || {{ echo "GENESPACE did not complete: see $LOG" >&2; exit 1; }}
        # the completion line, with the steps skipped, if any
        grep "=== genespace complete ===" "$LOG" | tail -n 1 > "{output.done}"
        """
