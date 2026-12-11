"""Create a tiny, clearly labelled local fixture for interactive owner acceptance."""

import gzip

from recombination.core.path_utils import contained_path
from recombination.config.run_config import new_template, save_new_config, reserve_output, execution_settings
from recombination.reference.cache_policy import DEMO_FASTA, DEMO_BANDS


def create_demo(workspace, execution_defaults=None):
    config, path = new_template(workspace)
    if execution_defaults:
        config["execution"] = execution_settings(config, execution_defaults)
    config["run"]["title"] = "M3 synthetic reference demo - not biological data"
    config["chromosomes"] = ["chr1", "chr2", "chrM"]
    config["reference"].update({
        "assembly": "synthetic-M3", "verification": {},
        "source": {"kind": "fasta", "location": "input/genome/demo.fa.gz"},
        "chromosome_sizes": {"kind": "calculate", "location": None},
        "cytobands": {"kind": "local", "location": "input/demo_cytobands.tsv"}})
    save_new_config(config, path)
    contained_path("input/genome/demo.fa.gz", path.parent).write_bytes(gzip.compress(DEMO_FASTA, mtime=0))
    contained_path("input/demo_cytobands.tsv", path.parent).write_bytes(DEMO_BANDS)
    reserve_output(config, path)
    return config, path
