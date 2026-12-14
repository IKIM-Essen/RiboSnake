from snakemake.exceptions import WorkflowError

if config["bowtie"] and config["datatype"] == "SampleData[SequencesWithQuality]":
    raise WorkflowError(
        "Single-end Bowtie host-read removal is disabled: the legacy filtering "
        "command does not require the unmapped flag and can retain host-mapped "
        "reads. This combination needs a separately validated scientific correction."
    )


if config["bowtie"] == True:

    rule create_bowtie_db:
        input:
            "resources/ref-genome_upper.fna",
        output:
            dirc=directory("resources/bowtie_DB/"),
        threads: config["threads"]
        params:
            filename="bowtie_host_DB",
            threads=lambda wildcards, threads: require_tool_threads(
                threads, config["threads"], "threads"
            ),
        log:
            "logs/bowtie_db.log",
        conda:
            "../envs/python.yaml"
        shell:
            "mkdir {output.dirc:q} \n"
            "bowtie2-build {input:q} {output.dirc:q}/{params.filename} --threads {params.threads}"

    if config["datatype"] == "SampleData[PairedEndSequencesWithQuality]":

        rule map_sequences:
            input:
                db="resources/bowtie_DB",
                read1=lambda wildcards: get_input_read(
                    f"{wildcards.names}_L001_R1_001.fastq.gz"
                ),
                read2=lambda wildcards: get_input_read(
                    f"{wildcards.names}_L001_R2_001.fastq.gz"
                ),
            output:
                temp("results/{date}/out/bowtie/{names}_mapped_and_unmapped.sam"),
            threads: config["threads"]
            params:
                threads=lambda wildcards, threads: require_tool_threads(
                    threads, config["threads"], "threads"
                ),
            log:
                "logs/{date}/bowtie/{names}_mapping.log",
            conda:
                "../envs/python.yaml"
            shell:
                "bowtie2 -x {input.db:q}/bowtie_host_DB "
                "-1 {input.read1:q} "
                "-2 {input.read2:q} "
                "-p {params.threads} "
                "-S {output:q} "
                "2> {log:q} "

    if config["datatype"] == "SampleData[SequencesWithQuality]":

        rule map_sequences:
            input:
                db="resources/bowtie_DB",
                read1=lambda wildcards: get_input_read(
                    f"{wildcards.names}_L001_R1_001.fastq.gz"
                ),
            output:
                temp("results/{date}/out/bowtie/{names}_mapped_and_unmapped.sam"),
            threads: config["threads"]
            params:
                threads=lambda wildcards, threads: require_tool_threads(
                    threads, config["threads"], "threads"
                ),
            log:
                "logs/{date}/bowtie/{names}_mapping.log",
            conda:
                "../envs/python.yaml"
            shell:
                "bowtie2 -x {input.db:q}/bowtie_host_DB {input.read1:q} -p {params.threads}  -S {output:q} "
                "2> {log:q} "

    rule sam_to_bam:
        input:
            "results/{date}/out/bowtie/{names}_mapped_and_unmapped.sam",
        output:
            temp("results/{date}/out/bowtie/{names}_mapped_and_unmapped.bam"),
        log:
            "logs/{date}/bowtie/{names}_sam_to_bam.log",
        conda:
            "../envs/python.yaml"
        shell:
            "samtools view -bS {input:q} > {output:q} " "2> {log:q} "

    if config["datatype"] == "SampleData[PairedEndSequencesWithQuality]":

        rule filter_unmapped:
            input:
                "results/{date}/out/bowtie/{names}_mapped_and_unmapped.bam",
            output:
                temp("results/{date}/out/bowtie/{names}_bothReadsUnmapped.bam"),
            log:
                "logs/{date}/bowtie/{names}_filter_unmapped.log",
            conda:
                "../envs/python.yaml"
            shell:
                "samtools view -b -f 12 -F 256 " "{input:q} > {output:q} " "2> {log:q} "

        rule split_paired:
            input:
                "results/{date}/out/bowtie/{names}_bothReadsUnmapped.bam",
            output:
                read1="results/{date}/bowtie/data/{names}_L001_R1_001.fastq.gz",
                read2="results/{date}/bowtie/data/{names}_L001_R2_001.fastq.gz",
                sorted="results/{date}/bowtie/{names}_bothReadsUnmapped_sorted.bam",
            # samtools fastq uses eight compression workers in addition to
            # its main thread; sort's two threads run before this command.
            threads: 9
            params:
                fastq_threads=lambda wildcards, threads: require_tool_threads(
                    threads, 9, "samtools fastq -@ 8 plus main thread"
                )
                - 1,
            log:
                "logs/{date}/bowtie/{names}_split_paired.log",
            conda:
                "../envs/python.yaml"
            shell:
                "samtools sort -n -m 5G -@ 2 {input:q} -o {output.sorted:q} 2> {log:q} \n"
                "samtools fastq -@ {params.fastq_threads} {output.sorted:q} "
                "-1 {output.read1:q} "
                "-2 {output.read2:q} "
                "-0 /dev/null -s /dev/null -n "
                "2> {log:q} "

    if config["datatype"] == "SampleData[SequencesWithQuality]":

        rule filter_unmapped:
            input:
                "results/{date}/out/bowtie/{names}_mapped_and_unmapped.bam",
            output:
                temp("results/{date}/out/bowtie/{names}_bothReadsUnmapped.bam"),
            log:
                "logs/{date}/bowtie/{names}_filter_unmapped.log",
            conda:
                "../envs/python.yaml"
            shell:
                "samtools view -b -F 256 " "{input:q} > {output:q} " "2> {log:q} "

        rule split_paired:
            input:
                "results/{date}/out/bowtie/{names}_bothReadsUnmapped.bam",
            output:
                read1="results/{date}/bowtie/data/{names}_L001_R1_001.fastq.gz",
                sorted="results/{date}/bowtie/{names}_bothReadsUnmapped_sorted.bam",
            threads: 2
            params:
                sort_threads=lambda wildcards, threads: require_tool_threads(
                    threads, 2, "samtools sort -@ 2"
                ),
            log:
                "logs/{date}/bowtie/{names}_split_paired.log",
            conda:
                "../envs/python.yaml"
            shell:
                "samtools sort -n -m 5G -@ {params.sort_threads} {input:q} -o {output.sorted:q} 2> {log:q} \n"
                "samtools fastq -0 {output.read1:q} {output.sorted:q} "
                "2> {log:q} "

    rule get_human_reads:
        input:
            "results/{date}/out/bowtie/{names}_mapped_and_unmapped.bam",
        output:
            "results/{date}/out/bowtie/readcount/{names}_aligned_reads_count.txt",
        log:
            "logs/{date}/bowtie/{names}_humanreads.log",
        conda:
            "../envs/python.yaml"
        shell:
            "samtools view -F 4 -c {input:q} > {output:q} " "2> {log:q} "

    rule complete_human_count:
        input:
            expand(
                "results/{{date}}/out/bowtie/readcount/{names}_aligned_reads_count.txt",
                names=get_reads_for_kraken(),
            ),
        output:
            "results/{date}/visual/sample_frequencys_difference.csv",
        log:
            "logs/{date}/bowtie/humanreads_complete.log",
        conda:
            "../envs/python.yaml"
        script:
            "../scripts/bowtie_frequency.py"
