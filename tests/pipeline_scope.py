"""Keep numeric-stage regressions independent of expensive image rendering.

S08's actual pipeline/rendering acceptance is in test_d3u_circos.
"""

from dataclasses import replace
from recombination.core.pipeline_stages import reference_stages_for


def stages_through_s07(config, root):
    return [replace(stage, enabled=lambda config: False) if stage.id == "S08" else stage
            for stage in reference_stages_for(config, root)]
