"""Create a tiny, clearly labelled local fixture for interactive owner acceptance."""

import gzip

from recombination.core.path_utils import contained_path
from recombination.config.run_config import new_template, save_new_config, reserve_output


def create_demo(workspace):
    config, path = new_template(workspace)
    config["run"]["title"] = "M3 synthetic reference demo - not biological data"
    config["chromosomes"] = ["chr1", "chr2", "chrM"]
    config["reference"].update({
        "assembly": "synthetic-M3", "verification": {},
        "source": {"kind": "fasta", "location": "input/genome/demo.fa.gz"},
        "chromosome_sizes": {"kind": "calculate", "location": None},
        "cytobands": {"kind": "local", "location": "input/demo_cytobands.tsv"}})
    save_new_config(config, path)
    contained_path("input/genome/demo.fa.gz", path.parent).write_bytes(gzip.compress(
        b">1 synthetic-only\nACGTacgtNN\n>chr02 synthetic-only\nATATATRY\n>MT synthetic-only\nACGT\n"))
    contained_path("input/demo_cytobands.tsv", path.parent).write_text(
        "chr1\t0\t5\tp1\tgneg\nchr1\t5\t10\tq1\tacen\nchr2\t0\t8\tp1\tacen\n", encoding="utf-8")
    reserve_output(config, path)
    return config, path
