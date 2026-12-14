rule validate_metadata:
    input:
        sample_tsv=SAMPLE_SHEET,
        sample_info=SAMPLE_INFO,
        metadata=config["metadata"],
    output:
        touch("results/validate_metadata.ok"),
    log:
        "logs/validate_metadata.log",
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/validate_metadata.py"
