rule render_notebook_review:
    input:
        counts="results/{date}/visual/report/taxa_collapsed_absolute.tsv",
        relative="results/{date}/visual/report/taxa_collapsed_relative.tsv",
        metadata=SAMPLE_SHEET,
        config="results/{date}/out/config.effective.yaml",
        helper_data=workflow.source_path("../scripts/notebook_data.py"),
        helper_graphics=workflow.source_path("../scripts/notebook_graphics.py"),
        template=workflow.source_path("../notebooks/review.py.ipynb"),
        environment=workflow.source_path("../envs/notebook.yaml"),
    output:
        review=report(
            directory("results/{date}/visual/report/notebook-review"),
            htmlindex="review.html",
            caption="../report/notebook-review.rst",
            category="5. Notebook review",
        ),
    params:
        top_taxa=config.get("notebook-top-taxa", 12),
        context=config.get("notebook-context", ""),
    threads: 1
    resources:
        mem_mb=2048,
        runtime=10,
    log:
        log="logs/{date}/notebooks/notebook-review.log",
    conda:
        "../envs/notebook.yaml"
    script:
        "../scripts/execute_notebook_review.py"


rule notebook_review:
    input:
        expand(
            "results/{date}/visual/report/notebook-review",
            date=get_date(),
        ),
