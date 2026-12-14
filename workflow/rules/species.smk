if SPECIES_EVIDENCE_ENABLED:

    rule species_trim_primers:
        input:
            "results/{date}/out/demux-paired-end.qza",
        output:
            "results/{date}/out/species-primer-trimmed.qza",
        threads: config["threads"]
        params:
            primer_f=f"^{SPECIES_FORWARD_PRIMER}",
            primer_r=f"^{SPECIES_REVERSE_PRIMER}",
            threads=lambda wildcards, threads: require_tool_threads(
                threads, config["threads"], "threads"
            ),
        log:
            "logs/{date}/species/trim-primers.log",
        conda:
            "../envs/qiime-only-env.yaml"
        shell:
            """
            qiime cutadapt trim-paired \\
                --i-demultiplexed-sequences {input:q} \\
                --p-front-f {params.primer_f:q} \\
                --p-front-r {params.primer_r:q} \\
                --p-error-rate 0.1 \\
                --p-times 1 \\
                --p-no-indels \\
                --p-match-adapter-wildcards \\
                --p-discard-untrimmed \\
                --p-minimum-length 1 \\
                --p-cores {params.threads} \\
                --o-trimmed-sequences {output:q} \\
                --verbose > {log:q} 2>&1
            """

    rule species_export_inputs:
        input:
            sequences="results/{date}/out/seq-cluster-filtered.qza",
            table="results/{date}/out/table-cluster-filtered.qza",
        output:
            sequences="results/{date}/out/species-evidence-inputs/sequences/dna-sequences.fasta",
            biom=temp("results/{date}/out/species-evidence-inputs/counts/feature-table.biom"),
            counts="results/{date}/out/species-evidence-inputs/feature-counts.tsv",
        params:
            sequence_dir=lambda wildcards, output: str(Path(output.sequences).parent),
            table_dir=lambda wildcards, output: str(Path(output.biom).parent),
        threads: 1
        log:
            "logs/{date}/species/export-inputs.log",
        conda:
            "../envs/qiime-only-env.yaml"
        shell:
            """
            exec > {log:q} 2>&1
            qiime tools export \\
                --input-path {input.sequences:q} \\
                --output-path {params.sequence_dir:q}
            qiime tools export \\
                --input-path {input.table:q} \\
                --output-path {params.table_dir:q}
            biom convert -i {output.biom:q} -o {output.counts:q} --to-tsv
            """

    rule classify_species_evidence:
        input:
            sequences="results/{date}/out/species-evidence-inputs/sequences/dna-sequences.fasta",
            counts="results/{date}/out/species-evidence-inputs/feature-counts.tsv",
            reference_fasta=SPECIES_EVIDENCE["reference-fasta"],
            reference_taxonomy=SPECIES_EVIDENCE["reference-taxonomy"],
            manifest=SPECIES_EVIDENCE["manifest"],
            sample_metadata=config["metadata"],
            helper=workflow.source_path("../scripts/species_evidence.py"),
        output:
            evidence=report(
                directory("results/{date}/visual/report/species-evidence"),
                htmlindex="index.html",
                caption="../report/species-evidence.rst",
                category="6. Species evidence",
            ),
        threads: 1
        resources:
            mem_mb=2048,
            runtime=10,
        log:
            "logs/{date}/species/classify-evidence.log",
        conda:
            "../envs/snakemake.yaml"
        shell:
            """
            python {input.helper:q} \\
                --sequences {input.sequences:q} \\
                --counts {input.counts:q} \\
                --reference-fasta {input.reference_fasta:q} \\
                --reference-taxonomy {input.reference_taxonomy:q} \\
                --manifest {input.manifest:q} \\
                --sample-metadata {input.sample_metadata:q} \\
                --output-dir {output.evidence:q} > {log:q} 2>&1
            """


rule species_evidence:
    input:
        get_species_evidence_target,
