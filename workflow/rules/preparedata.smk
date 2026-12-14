rule data_prep:
    input:
        metadata=config["metadata"],
        reads=lambda wildcards: sorted(
            str(path) for path in Path(config["input"]).glob("*.fastq.gz")
        ),
    output:
        metadata=SAMPLE_SHEET,
        sample_info=SAMPLE_INFO,
    params:
        datatype=config["datatype"],
        source=config["input"],
        staging=config["data"],
    priority: 50
    log:
        "logs/data_prep.log",
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/create_sample_metadata.py"
