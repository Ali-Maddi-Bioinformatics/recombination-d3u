"""Keep numeric-stage regressions independent of expensive image rendering.

S08's actual pipeline/rendering acceptance is in test_d3u_circos; S09 has
independent CENP-B fixtures in test_cenp_b_pipeline.
"""

from dataclasses import replace
from recombination.core.pipeline_stages import reference_stages_for


def stages_through_s07(config, root):
    return [replace(stage, enabled=lambda config: False) if stage.id in {"S08", "S09", "S10"} else stage
            for stage in reference_stages_for(config, root)]


def stages_through_s08(config, root):
    return [replace(stage, enabled=lambda config: False) if stage.id in {"S09", "S10"} else stage
            for stage in reference_stages_for(config, root)]


def stages_through_s09(config, root):
    return [replace(stage, enabled=lambda config: False) if stage.id == "S10" else stage
            for stage in reference_stages_for(config, root)]
