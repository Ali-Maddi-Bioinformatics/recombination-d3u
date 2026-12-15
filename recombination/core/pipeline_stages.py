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
    from recombination.core.final_results import build_results, finish_results, settings as result_settings, runtime_settings as result_runtime
    from recombination.core.result_progress import report_results
    from recombination.core.result_execution import execute_results
    from recombination.analysis.cenp_b_figures import build_figures as build_cenp_figures, finish_figures as finish_cenp_figures, settings as cenp_figure_settings
    from recombination.core.cenp_b_plot_progress import report_figures as report_cenp_figures
    from recombination.analysis.cenp_b_pipeline import build_candidates, finish_candidates, settings as cenp_settings
    from recombination.core.cenp_b_progress import report_candidates
    from recombination.core.cenp_b_execution import execute_candidates
    from recombination.analysis.d3u_circos import build_figures, finish_figures, settings as figure_settings
    from recombination.core.circos_progress import report_figures
    from recombination.analysis.d3u_statistics import build_statistics, finish_statistics, settings as statistics_settings
    from recombination.core.statistics_progress import report_statistics
    from recombination.analysis.d3u_bins import build_bins, finish_bins, settings as bin_settings
    from recombination.core.bin_progress import report_bins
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
        Stage("S06", "Build genomic bins", ("S05", "S03"), enabled=lambda c: stats(c) or plots(c),
              version="m6-bins-legacy-1", settings=bin_settings, handler=build_bins, finalize=finish_bins,
              content_units=True, reporting=report_bins),
        Stage("S07", "Compute D3U statistics and regional annotations", ("S06", "S03"), enabled=stats,
              version="m6-poisson-legacy-1", settings=statistics_settings, handler=build_statistics,
              finalize=finish_statistics, content_units=True, reporting=report_statistics),
        Stage("S08", "Render D3U Circos figures", ("S06", "S03"), enabled=plots,
              version="m7-circos-1", settings=figure_settings, handler=build_figures,
              finalize=finish_figures, content_units=True, reporting=report_figures),
        Stage("S09", "Scan CENP-B candidates", ("S02", "S03"), enabled=cenp,
              version="m8-cenp-b-1", settings=cenp_settings, handler=build_candidates,
              finalize=finish_candidates, content_units=True, reporting=report_candidates, executor=execute_candidates),
        Stage("S10", "Render CENP-B figures", ("S09", "S03"), enabled=cenp,
              version="m8-cenp-b-figures-1", settings=cenp_figure_settings,
              handler=build_cenp_figures, finalize=finish_cenp_figures,
              content_units=True, reporting=report_cenp_figures),
    ]
    # Required branches depend on requested results; disabled work cannot block export.
    stages.append(Stage("S11", "Validate and export requested deliverables", (),
                        version="m9-final-results-1", settings=result_settings, handler=build_results,
                        finalize=finish_results, content_units=True, runtime_settings=result_runtime,
                        reporting=report_results, executor=execute_results))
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
    from recombination.analysis.d3u_bins import shared_policy, hide_disabled_bins
    from recombination.analysis.d3u_statistics import shared_policy as statistics_policy, hide_disabled_statistics
    from recombination.analysis.d3u_circos import shared_policy as figure_policy, hide_disabled_figures
    from recombination.analysis.cenp_b_pipeline import shared_policy as cenp_policy, hide_disabled_candidates
    from recombination.analysis.cenp_b_figures import shared_policy as cenp_figure_policy, hide_disabled_figures as hide_disabled_cenp_figures
    from recombination.analysis.d3u_pipeline import hide_unrequested_exports
    def finish_configuration(context, config, receipt):
        hide_unrequested_exports(context, config, receipt)
        hide_disabled_bins(context, config, receipt)
        hide_disabled_statistics(context, config, receipt)
        hide_disabled_figures(context, config, receipt)
        hide_disabled_candidates(context, config, receipt)
        hide_disabled_cenp_figures(context, config, receipt)
    stages[0] = replace(stages[0], finalize=finish_configuration)
    stages[6] = replace(stages[6], shared=lambda c: shared_policy(c, root))
    stages[7] = replace(stages[7], shared=lambda c: statistics_policy(c, root))
    stages[8] = replace(stages[8], shared=lambda c: figure_policy(c, root))
    stages[9] = replace(stages[9], shared=lambda c: cenp_policy(c, root))
    stages[10] = replace(stages[10], shared=lambda c: cenp_figure_policy(c, root))
    stages[1] = replace(stages[1], inputs=lambda c: local_inputs(c, root, ("source",)))
    stages[3] = replace(stages[3], inputs=lambda c: local_inputs(c, root, ("chromosome_sizes", "cytobands")))
    for index in (1, 2, 3, 4, 5):
        stage_id = stages[index].id
        stages[index] = replace(stages[index], shared=lambda c, stage_id=stage_id: stage_policy(stage_id, c, root))
    return stages
