"""Approved stage graph. Scientific adapters are added in later milestones."""

import json

from recombination.core.pipeline_runner import Stage


def configuration_stage(context, config):
    def produce(folder):
        (folder / "validation.json").write_text(json.dumps({
            "schema_version": config["schema_version"], "run_id": config["run"]["id"],
            "input_file": "input.json", "paths": config["paths"],
            "status": "configuration_valid", "sequence_content_verified": False,
        }, indent=2) + "\n", encoding="utf-8")
        return ["validation.json"]

    def validate(paths):
        result = json.loads(paths[0].read_text(encoding="utf-8"))
        return result["run_id"] == config["run"]["id"] and result["status"] == "configuration_valid"

    context.unit("configuration", produce, validate)


def default_stages():
    from recombination.core.d3u_progress import report_d3u
    from recombination.core.d3u_execution import execute_d3u
    from recombination.analysis.d3u_pipeline import (extract, build_maps, finish_maps,
                                                   hide_unrequested_exports, settings as d3u_settings)
    from recombination.reference.reference_preparation import (acquire, acquisition_settings, genome_settings, finish_acquisition,
                                       prepare_sequences, finish_sequences,
                                       prepare_annotations, finish_annotations)
    d3u = lambda c: any(c["outputs"][key] for key in ("d3u_tables", "statistics", "circos"))
    any_analysis = lambda c: d3u(c) or c["optional_analyses"]["cenp_b"]
    stats = lambda c: c["outputs"]["statistics"]
    plots = lambda c: c["outputs"]["circos"]
    cenp = lambda c: c["optional_analyses"]["cenp_b"]
    stages = [
        Stage("S00", "Validate saved configuration", settings=lambda c: {
            "schema_version": c["schema_version"], "run_id": c["run"]["id"], "paths": c["paths"]},
              handler=configuration_stage, finalize=hide_unrequested_exports),
        Stage("S01", "Acquire or locate reference sources", ("S00",), enabled=any_analysis,
              version="m3-1", settings=genome_settings, handler=acquire, finalize=finish_acquisition),
        Stage("S02", "Prepare selected chromosome sequences", ("S01",), enabled=any_analysis,
              version="m3-1", settings=lambda c: {"chromosomes": c["chromosomes"], "species": c["reference"]["species"]},
              handler=prepare_sequences, finalize=finish_sequences),
        Stage("S03", "Prepare and verify reference annotations", ("S02",), enabled=any_analysis,
              version="m3-1", settings=acquisition_settings, handler=prepare_annotations, finalize=finish_annotations),
        Stage("S04", "Extract D3U occurrences", ("S02",), enabled=d3u,
              version="m4-legacy-1", settings=d3u_settings, handler=extract, content_units=True,
              reporting=report_d3u, executor=execute_d3u),
        Stage("S05", "Build D3U maps and summaries", ("S04",), enabled=d3u,
              version="m4-legacy-1", settings=d3u_settings, handler=build_maps, finalize=finish_maps,
              content_units=True, reporting=report_d3u, executor=execute_d3u),
        Stage("S06", "Build genomic bins", ("S05",), enabled=lambda c: stats(c) or plots(c),
              settings=lambda c: {"bin_size_bp": c["analysis"]["bin_size_bp"]},
              unavailable="D3U extraction/maps are complete; binning and statistics integration is scheduled for M6."),
        Stage("S07", "Compute D3U statistics and regional annotations", ("S06", "S03"), enabled=stats,
              settings=lambda c: c["analysis"]),
        Stage("S08", "Render D3U Circos figures", ("S06", "S03"), enabled=plots,
              settings=lambda c: {"formats": c["outputs"]["formats"], "dpi": c["outputs"]["dpi"]}),
        Stage("S09", "Scan CENP-B candidates", ("S03",), enabled=cenp),
        Stage("S10", "Render CENP-B figures", ("S09", "S03"), enabled=cenp,
              settings=lambda c: {"formats": c["outputs"]["formats"], "dpi": c["outputs"]["dpi"]}),
    ]
    # Required branches depend on requested results; disabled work cannot block export.
    stages.append(Stage("S11", "Validate and export requested deliverables", (),
                        settings=lambda c: {"outputs": c["outputs"], "optional": c["optional_analyses"]},
                        unavailable="Final export integration is scheduled for M9."))
    return stages


def stages_for(config):
    stages = default_stages()
    dependencies = ["S00"]
    if config["outputs"]["d3u_tables"]:
        dependencies.append("S05")
    if config["outputs"]["statistics"]:
        dependencies.append("S07")
    if config["outputs"]["circos"]:
        dependencies.append("S08")
    if config["optional_analyses"]["cenp_b"]:
        dependencies.append("S10")
    from dataclasses import replace
    stages[-1] = replace(stages[-1], dependencies=tuple(dependencies))
    return stages


def reference_stages_for(config, root):
    """Bind filesystem input discovery to the selected run, never project paths."""
    from dataclasses import replace
    from recombination.reference.reference_preparation import local_inputs
    from recombination.reference.cache_policy import stage_policy
    stages = stages_for(config)
    stages[1] = replace(stages[1], inputs=lambda c: local_inputs(c, root, ("source",)))
    stages[3] = replace(stages[3], inputs=lambda c: local_inputs(c, root, ("chromosome_sizes", "cytobands")))
    for index in (1, 2, 3, 4, 5):
        stage_id = stages[index].id
        stages[index] = replace(stages[index], shared=lambda c, stage_id=stage_id: stage_policy(stage_id, c, root))
    return stages
