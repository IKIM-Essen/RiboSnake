if config["datatype"] == "SampleData[PairedEndSequencesWithQuality]":

    rule kraken_analysis:
        input:
            db="resources/filtering-database/",
            read1=lambda wildcards: get_input_read(
                f"{wildcards.sample}_L001_R1_001.fastq.gz"
            ),
            read2=lambda wildcards: get_input_read(
                f"{wildcards.sample}_L001_R2_001.fastq.gz"
            ),
        output:
            report="results/{date}/out/kraken/{sample}.kreport2",
        resources:
            mem_mb=100,
        threads: 1
        params:
            threads=1,
        log:
            "logs/{date}/kraken/{sample}.log",
        conda:
            "../envs/python.yaml"
        shell:
            "(kraken2 --db {input.db:q} --memory-mapping --threads {params.threads} --paired --use-names --report {output.report:q} {input.read1:q} {input.read2:q}) 2> {log:q}"


if config["datatype"] == "SampleData[SequencesWithQuality]":

    rule kraken_analysis:
        input:
            db="resources/filtering-database/",
            read=lambda wildcards: get_input_read(
                f"{wildcards.sample}_L001_R1_001.fastq.gz"
            ),
        output:
            report="results/{date}/out/kraken/{sample}.kreport2",
        resources:
            mem_mb=100,
        threads: 1
        params:
            threads=1,
        log:
            "logs/{date}/kraken/{sample}.log",
        conda:
            "../envs/python.yaml"
        shell:
            "(kraken2 --db {input.db:q} --memory-mapping --threads {params.threads} --use-names --report {output.report:q} {input.read:q}) 2> {log:q}"


rule fastqc:
    input:
        lambda wildcards: get_input_read(wildcards.names),
    output:
        html="results/{date}/out/fastqc/{names}.html",
        zip="results/{date}/out/fastqc/{names}_fastqc.zip",
    log:
        "logs/{date}/fastqc/{names}.log",
    threads: 8
    wrapper:
        "v1.3.1/bio/fastqc"


rule multiqc_report:
    input:
        expand(
            "results/{{date}}/out/fastqc/{names}_fastqc.zip",
            names=get_filenames(),
        ),
        expand(
            "results/{{date}}/out/kraken/{sample}.kreport2",
            sample=get_reads_for_kraken(),
        ),
    output:
        report(
            "results/{date}/visual/report/multiqc.html",
            caption="../report/multiqc.rst",
            htmlindex="multiqc.html",
            category="4. Qualitycontrol",
        ),
    log:
        "logs/{date}/multiqc.log",
    wrapper:
        "v3.3.3/bio/multiqc"
