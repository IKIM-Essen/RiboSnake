from snakemake.exceptions import WorkflowError

if config["datatype"] == "SampleData[SequencesWithQuality]" and config["Modus"] in {
    "vsearch",
    "reduced",
}:
    raise WorkflowError(
        "Single-end vsearch/reduced runs are disabled: the current analysis "
        "graphs and reports require joined paired-end reads. Supply paired-end "
        "data, or explicitly review whether the different DADA2 single-end "
        "method is appropriate for this analysis."
    )


rule get_database:
    output:
        genomic=temp("resources/ref-genome.fna.gz"),
        kraken=temp("resources/filtering-database.tgz"),
    params:
        genomic=str(config["database"]["ref-genome"]),
        kraken=str(config["database"]["kraken-db"]),
    log:
        "logs/prep_database.log",
    conda:
        "../envs/python.yaml"
    shell:
        "cd resources; "
        "wget -O ref-genome.fna.gz {params.genomic}; "
        "wget -O filtering-database.tgz {params.kraken}; "


# rule rna_to_dna_SILVA:
#    input:
#        "resources/silva-138.1-ssu-nr99-rna-seqs.qza",
#   output:
#       temp("resources/silva-138-99-seqs.qza"),
#   log:
#       "logs/prerp_SILVA_toDNA.log",
#   conda:
#       "../envs/qiime-only-env.yaml"
#   shell:
#       "qiime rescript reverse-transcribe "
#       "--i-rna-sequences {input} "
#       "--o-dna-sequences {output} "
#       "2> {log}"
rule unzip_ref_gen:
    input:
        archive="resources/ref-genome.fna.gz",
        validated="results/validate_metadata.ok",
    output:
        temp("resources/ref-genome.fna"),
    log:
        "logs/unzip_ref_gen.log",
    conda:
        "../envs/python.yaml"
    shell:
        "gzip -dc {input.archive:q} > {output:q} 2> {log:q}; "


rule lower_to_upper:
    input:
        "resources/ref-genome.fna",
    output:
        temp("resources/ref-genome_upper.fna"),
    log:
        "logs/lower_to_upper_fasta.log",
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/lower_to_upper_fasta.py"


rule import_ref_genome:
    input:
        "resources/ref-genome_upper.fna",
    output:
        temp("resources/ref-genome_upper.qza"),
    log:
        "logs/import_ref_gen.log",
    conda:
        "../envs/qiime-only-env.yaml"
    shell:
        "qiime tools import "
        "--input-path {input:q} "
        "--output-path {output:q} "
        "--type 'FeatureData[Sequence]' "
        "2> {log:q} "


rule unzip_kraken:
    input:
        "resources/filtering-database.tgz",
    output:
        temp(directory("resources/filtering-database")),
    log:
        "logs/unzip_kraken_db.log",
    conda:
        "../envs/python.yaml"
    shell:
        "cd resources; "
        "mkdir filtering-database; "
        "cd ..;"
        "tar -zxvf {input:q} --directory resources/filtering-database;"
        "cd resources/filtering-database;"
        "cp */* .;"
        "cd ..;"
        "rm -rf filtering-database/*/;"


if config["bowtie"] == False:

    rule read_samples:
        input:
            tsv=SAMPLE_SHEET,
            info=SAMPLE_INFO,
            reads=lambda wildcards: get_input_reads(),
            validated="results/validate_metadata.ok",
        output:
            temp("results/{date}/out/demux-paired-end.qza"),
        params:
            direc=lambda wildcards: get_data_dir(),
            datatype=config["datatype"],
        log:
            "logs/{date}/preprocessing/read-samples.log",
        conda:
            "../envs/qiime-only-env.yaml"
        shell:
            "qiime tools import "
            "--type {params.datatype:q} "
            "--input-path {params.direc:q} "
            "--input-format CasavaOneEightSingleLanePerSampleDirFmt "
            "--output-path {output:q} "
            "2> {log:q} "


if (
    config["bowtie"] == True
    and config["datatype"] == "SampleData[PairedEndSequencesWithQuality]"
):

    rule read_samples:
        input:
            expand(
                "results/{{date}}/bowtie/data/{names}_L001_R1_001.fastq.gz",
                names=get_reads_for_kraken(),
            ),
            expand(
                "results/{{date}}/bowtie/data/{names}_L001_R2_001.fastq.gz",
                names=get_reads_for_kraken(),
            ),
            tsv=SAMPLE_SHEET,
            info=SAMPLE_INFO,
            validated="results/validate_metadata.ok",
        output:
            temp("results/{date}/out/demux-paired-end.qza"),
        params:
            dirc="results/{date}/bowtie/data/",
            datatype=config["datatype"],
        log:
            "logs/{date}/preprocessing/read-samples.log",
        conda:
            "../envs/qiime-only-env.yaml"
        shell:
            "qiime tools import "
            "--type {params.datatype:q} "
            "--input-path {params.dirc:q} "
            "--input-format CasavaOneEightSingleLanePerSampleDirFmt "
            "--output-path {output:q} "
            "2> {log:q} "


if (
    config["bowtie"] == True
    and config["datatype"] == "SampleData[SequencesWithQuality]"
):

    rule read_samples:
        input:
            expand(
                "results/{{date}}/bowtie/data/{names}_L001_R1_001.fastq.gz",
                names=get_reads_for_kraken(),
            ),
            tsv=SAMPLE_SHEET,
            info=SAMPLE_INFO,
            validated="results/validate_metadata.ok",
        output:
            temp("results/{date}/out/demux-paired-end.qza"),
        params:
            dirc="results/{date}/bowtie/data/",
            datatype=config["datatype"],
        log:
            "logs/{date}/preprocessing/read-samples.log",
        conda:
            "../envs/qiime-only-env.yaml"
        shell:
            "qiime tools import "
            "--type {params.datatype:q} "
            "--input-path {params.dirc:q} "
            "--input-format CasavaOneEightSingleLanePerSampleDirFmt "
            "--output-path {output:q} "
            "2> {log:q} "


if config["Modus"] == "vsearch" or config["Modus"] == "reduced":

    rule trim_paired:
        input:
            "results/{date}/out/demux-paired-end.qza",
        output:
            temp("results/{date}/out/trimmed-seqs.qza"),
        threads: config["threads"]
        params:
            datatype=config["datatype"],
            adapter1=config["adapter1"],
            adapter2=config["adapter2"],
            primer1=config["primertrimming"]["forward"],
            primer2=config["primertrimming"]["reverse"],
            error_rate=config["primertrimming"]["error_rate"],
            rep_times=config["primertrimming"]["rep_times"],
            overlap=config["primertrimming"]["overlap"],
            min_length=config["primertrimming"]["min_length"],
            threads=lambda wildcards, threads: require_tool_threads(
                threads, config["threads"], "threads"
            ),
        log:
            "logs/{date}/preprocessing/trim-paired.log",
        conda:
            "../envs/qiime-only-env.yaml"
        shell:
            """
            if [[ '${params.datatype}' == '$SampleData[PairedEndSequencesWithQuality]' ]] 
            then 
                qiime cutadapt trim-paired \
                --i-demultiplexed-sequences {input:q} \
                --p-cores {params.threads} \
                --p-adapter-f {params.adapter1} \
                --p-front-f {params.primer1} \
                --p-front-r {params.primer2} \
                --p-adapter-r {params.adapter2} \
                --p-error-rate {params.error_rate} \
                --p-times {params.rep_times} \
                --p-overlap {params.overlap} \
                --p-minimum-length {params.min_length} \
                --o-trimmed-sequences {output:q} \
                --verbose 2> {log:q}
            else 
                qiime cutadapt trim-single \
                --i-demultiplexed-sequences {input:q} \
                --p-cores {params.threads} \
                --p-adapter {params.primer1} \
                --p-front {params.primer2} \
                --p-error-rate {params.error_rate} \
                --p-times {params.rep_times} \
                --p-overlap {params.overlap} \
                --p-minimum-length {params.min_length} \
                --o-trimmed-sequences {output:q} \
                --verbose 2> {log:q}
            fi
            """


if (
    config["datatype"] == "SampleData[PairedEndSequencesWithQuality]"
    and config["Modus"] == "vsearch"
    or config["Modus"] == "reduced"
):

    rule join_ends:
        input:
            "results/{date}/out/trimmed-seqs.qza",
        output:
            temp("results/{date}/out/joined-seqs.qza"),
        threads: config["sequence_joining"]["threads"]
        params:
            minovlen=config["sequence_joining"]["seq_join_length"],
            minlen=config["sequence_joining"]["minlen"],
            maxdiffs=config["sequence_joining"]["maxdiffs"],
            #qmin=config["sequence_joining"]["qmin"],
            #qminout=config["sequence_joining"]["qminout"],
            #qmax=config["sequence_joining"]["qmax"],
            #qmaxout=config["sequence_joining"]["qmaxout"],
            threads=lambda wildcards, threads: require_tool_threads(
                threads,
                config["sequence_joining"]["threads"],
                "sequence_joining.threads",
            ),
        log:
            "logs/{date}/preprocessing/join-ends.log",
        conda:
            "../envs/qiime-only-env.yaml"
        shell:
            "qiime vsearch merge-pairs "
            "--i-demultiplexed-seqs {input:q} "
            "--p-allowmergestagger "
            "--p-minovlen {params.minovlen} "
            "--p-minlen {params.minlen} "
            "--p-maxdiffs {params.maxdiffs} "
            "--p-threads {params.threads} "
            "--o-merged-sequences {output:q} "
            "--verbose 2> {log:q}"
