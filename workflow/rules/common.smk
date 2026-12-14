from pathlib import Path
import sys

from snakemake.exceptions import WorkflowError

sys.path.insert(
    0, str(Path(workflow.source_path("../scripts/workflow_inputs.py")).parent)
)
from workflow_inputs import WorkflowInputs

try:
    RUN_INPUTS = WorkflowInputs(config)
except ValueError as error:
    raise WorkflowError(str(error)) from error

SAMPLE_SHEET = RUN_INPUTS.sample_sheet
SAMPLE_INFO = RUN_INPUTS.sample_info

SPECIES_EVIDENCE = config.get("species-evidence", {"enabled": False})
SPECIES_EVIDENCE_ENABLED = SPECIES_EVIDENCE.get("enabled", False)
SPECIES_FORWARD_PRIMER = "CCTACGGGNGGCWGCAG"
SPECIES_REVERSE_PRIMER = "GACTACHVGGGTATCTAATCC"

if SPECIES_EVIDENCE_ENABLED:
    if config["Modus"] != "DADA2":
        raise WorkflowError(
            "Species evidence requires Modus: DADA2. Clustered OTU counts cannot "
            "be assigned the species identity of their representative sequence."
        )
    if config["datatype"] != "SampleData[PairedEndSequencesWithQuality]":
        raise WorkflowError(
            "Species evidence currently requires paired-end DADA2 reads for the "
            "complete merged 341F/805R amplicon."
        )
    if (
        config["primertrimming"]["forward"] != SPECIES_FORWARD_PRIMER
        or config["primertrimming"]["reverse"] != SPECIES_REVERSE_PRIMER
    ):
        raise WorkflowError(
            "Species evidence requires the declared 341F/805R primers: "
            f"{SPECIES_FORWARD_PRIMER} and {SPECIES_REVERSE_PRIMER}."
        )
    if any(config["dada2-paired"][key] != 0 for key in ("trim-left-f", "trim-left-r")):
        raise WorkflowError(
            "Species evidence removes both anchored primers before DADA2. Set "
            "dada2-paired.trim-left-f and trim-left-r to 0 so the merged "
            "primer-excluded sequence can match the declared reference region."
        )


def get_date():
    return RUN_INPUTS.date


def get_samples():
    return RUN_INPUTS.samples["sample_name"].tolist()


def get_filenames():
    return list(RUN_INPUTS.read_by_name)


def get_input_reads():
    return RUN_INPUTS.input_reads()


def get_input_read(filename):
    return RUN_INPUTS.input_read(filename)


def get_data_dir():
    return RUN_INPUTS.data_directory()


def get_file_dir(name):
    return get_input_read(name)


def get_abundance(filename):
    return Path(filename).read_text()


def get_for_testing():
    return config["testing"]


def get_if_testing(string):
    return string if get_for_testing() else ""


def require_tool_threads(allocated, requested, label):
    """Keep the recorded tool setting and reject a smaller scheduler allocation."""
    if allocated < requested:
        raise WorkflowError(
            f"{label} requests {requested} CPUs, but this job has {allocated}. "
            "Increase --cores (or the job's site allocation), or explicitly lower "
            "the corresponding analysis setting and record that change."
        )
    return requested


def get_reads_for_kraken():
    return list(dict.fromkeys(name.rsplit("_L001_", 1)[0] for name in get_filenames()))


def get_metadata_columns():
    return RUN_INPUTS.metadata_columns("numeric")


def get_metadata_categorical_columns():
    return RUN_INPUTS.metadata_columns("categorical")


def get_ancom_columns():
    return config["ancom"]["metadata-column"]


def get_metric(diversity):
    return config["diversity"][diversity]["diversity-metric"]


def get_phylogenetic_metric(diversity):
    return config["diversity"][diversity]["phylogeny-metric"]


def get_complete_beta_metric():
    return get_phylogenetic_metric("beta") + get_metric("beta")


def get_notebook_report_inputs(wildcards):
    """Include the optional review in normal reports only when requested."""
    if config.get("notebook-report", False):
        return [f"results/{wildcards.date}/visual/report/notebook-review"]
    return []


def get_dada2_input(wildcards):
    if SPECIES_EVIDENCE_ENABLED:
        return f"results/{wildcards.date}/out/species-primer-trimmed.qza"
    return f"results/{wildcards.date}/out/demux-paired-end.qza"


def get_species_report_inputs(wildcards):
    if SPECIES_EVIDENCE_ENABLED:
        return [f"results/{wildcards.date}/visual/report/species-evidence"]
    return []


def get_species_evidence_target(wildcards):
    if not SPECIES_EVIDENCE_ENABLED:
        raise WorkflowError(
            "The species_evidence target requires species-evidence.enabled: true. "
            "Review config/species-evidence-v3v4.yaml and the species evidence "
            "documentation before enabling its primer-removal path."
        )
    return [f"results/{get_date()}/visual/report/species-evidence"]
