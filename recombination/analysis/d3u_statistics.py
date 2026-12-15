"""S07: independent Poisson, annotation, BH and publication checkpoints."""

import hashlib
from importlib.metadata import version
from pathlib import Path

import numpy as np
import pandas as pd

from recombination.analysis import poisson_kernels as kernels, d3u_bins as bins
from recombination.analysis.d3u_pipeline import identity
from recombination.core.artifact_refs import location_for, resolve_location
from recombination.core.pipeline_runner import Context, StageError, atomic_json, digest, read_json
from recombination.reference.reference_preparation import parent_manifest, manifest, json_unit
from recombination.reference.reference_io import read_lengths
from recombination.legacy import statistics_analysis as legacy

CONTRACT = "legacy-poisson-only-v1"
KEYS = kernels.NUMERIC_COLUMNS[:3]


def method_id():
    return {"contract": CONTRACT, "implementation": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
            "kernels": hashlib.sha256(Path(kernels.__file__).read_bytes()).hexdigest(),
            "legacy": hashlib.sha256(Path(legacy.__file__).read_bytes()).hexdigest(),
            "pandas": pd.__version__, "numpy": np.__version__}


def numeric_settings(config):
    return {**method_id(), "local_radius_bins": config["analysis"]["local_radius_bins"],
            "poisson_backend": "scipy-" + version("scipy") if legacy._scipy_poisson is not None else "legacy-fallback"}


def annotation_settings(config):
    return {**method_id(), **{key: config["analysis"][key] for key in ("telomere_radius_bp", "pericentromere_radius_bp")}}


def settings(config):
    return {**numeric_settings(config), **annotation_settings(config), "alpha": config["analysis"]["alpha"]}


def eligibility(config, root):
    from recombination.reference.cache_policy import standard_asset
    base = bins.shared_policy(config, root) is not None
    numeric = base and config["analysis"]["local_radius_bins"] == 15
    annotation = (base and standard_asset(config, root, "cytobands") is not None
                  and config["analysis"]["telomere_radius_bp"] == 1_000_000
                  and config["analysis"]["pericentromere_radius_bp"] == 2_500_000)
    return base, numeric, annotation


def shared_policy(config, root):
    base, numeric, annotation = eligibility(config, root)
    if base and numeric and annotation and config["analysis"]["alpha"] == .05:
        return {**bins.shared_policy(config, root), **settings(config)}
    return None


def plan(context, config):
    data = parent_manifest(context, "S06", "d3u_bins.json")
    artifacts = context.runner.state["stages"]["S03"]["artifacts"]
    def prepared(name):
        matches = [a for a in artifacts if context.runner.artifact_name(a) == name]
        if len(matches) != 1:
            raise StageError("S07 prepared reference artifact is missing or ambiguous.")
        return context.runner.resolve_artifact(matches[0])
    lengths = read_lengths(prepared("chromosome_lengths.csv"), config["reference"]["species"])
    resolve = lambda value: resolve_location(value, context.runner.root, context.runner.cache)
    records = [{"chromosome": item["chromosome"], "length": lengths[item["chromosome"]], "source": resolve(item["location"])}
               for item in data["tables"] if item["family"] == "chromosome"]
    if [r["chromosome"] for r in records] != data["chromosomes"] or any(r["chromosome"] == "chrM" for r in records):
        raise StageError("S07 chromosome selection disagrees with S06.")
    pairs = {item["signal"]: resolve(item["location"]) for item in data["tables"] if item["family"] == "pair"}
    if sorted(pairs) != data["signals"]:
        raise StageError("S07 signal selection disagrees with S06.")
    return records, data["signals"], pairs, prepared("cytobands.tsv")


def numeric_recipe(context, config, record):
    return {"role": "poisson-chromosome", "chromosome": record["chromosome"],
            "source": identity(context, record["source"]), **numeric_settings(config)}


def checkpoint(context, name, recipe, producer, validator, share):
    # Eligibility is per artifact: custom alpha/annotation cannot force default
    # numeric checkpoints to be calculated again or promote custom results.
    child = Context(context.runner, context.stage, digest(recipe))
    paths = child.unit(name, producer, validator, shared=recipe if share else False)
    context.artifacts.extend(child.artifacts)
    context.units.update(child.units)
    return paths


def read_table(path):
    return pd.read_csv(path, float_precision="round_trip")


def valid_table(path, columns, keys=None):
    try:
        frame = read_table(path)
        if list(frame.columns) != columns:
            return False
        if keys is not None and frame[KEYS].values.tolist() != keys:
            return False
        if "Signal_Type" in frame and not frame["Signal_Type"].eq("D3U").all():
            return False
        if "Chromosome" in frame and frame["Chromosome"].eq("chrM").any():
            return False
        for column in ["Poisson_Local_One_Sided_P"] + kernels.Q_COLUMNS:
            if column in frame:
                values = pd.to_numeric(frame[column], errors="raise")
                if not (values.isna() | ((values >= 0) & (values <= 1))).all():
                    return False
        if "Observed_Count" in frame:
            counts = frame["Observed_Count"]
            if counts.isna().any() or (counts < 0).any() or not (counts == counts.astype("int64")).all():
                return False
        return True
    except (OSError, ValueError, TypeError, KeyError, OverflowError):
        return False


def save_table(folder, filename, frame):
    frame.to_csv(folder / filename, index=False, encoding="utf-8-sig")
    return [filename]


def ordered_peaks(frame):
    if frame.empty:
        return frame.reset_index(drop=True)
    frame = frame.copy()
    frame["_Chromosome_Sort_Key"] = frame["Chromosome"].map(
        lambda value: "%02d_%02d" % legacy.chromosome_sort_key(value))
    return frame.sort_values(["D3U_Pair", "Signal_Type", "_Chromosome_Sort_Key"]).drop(
        columns=["_Chromosome_Sort_Key"]).reset_index(drop=True)


def correct_bh(frame):
    frame = frame.copy()
    frame["Poisson_Local_Q_Global_BH"] = legacy.benjamini_hochberg(frame["Poisson_Local_One_Sided_P"].to_numpy())
    # frame["Empirical_Local_Q_Global_BH"] = legacy.benjamini_hochberg(frame["Empirical_Local_One_Sided_P"].to_numpy())
    frame["Poisson_Local_Q_By_Signal_BH"] = np.nan
    # frame["Empirical_Local_Q_By_Signal_BH"] = np.nan
    for _, idx in frame.groupby("Signal_Type").groups.items():
        frame.loc[idx, "Poisson_Local_Q_By_Signal_BH"] = legacy.benjamini_hochberg(
            frame.loc[idx, "Poisson_Local_One_Sided_P"].to_numpy())
        # frame.loc[idx, "Empirical_Local_Q_By_Signal_BH"] = legacy.benjamini_hochberg(
        #     frame.loc[idx, "Empirical_Local_One_Sided_P"].to_numpy())
    return frame


def significant_peaks(frame, alpha):
    return frame[frame["Poisson_Local_Q_Global_BH"] <= alpha].sort_values(
        ["Poisson_Local_Q_Global_BH", "Poisson_Local_One_Sided_P", "D3U_Pair", "Signal_Type", "Chromosome"]
    ).reset_index(drop=True)


def build_statistics(context, config):
    records, signals, pair_sources, bands_path = plan(context, config)
    base_share, number_share, annotation_share = eligibility(config, context.runner.root)
    bands = kernels.load_annotations(bands_path)
    number_paths, annotation_paths = [], []
    if not records:
        context.runner.event(context.stage.id, "running", "NO_TESTS", "No analyzable chromosomes; no tests performed.")
    for record in records:
        name, label = record["chromosome"], legacy.standardize_chromosome_name(record["chromosome"])
        keys = [[signal, "D3U", label] for signal in signals]
        def produce_numbers(folder):
            frame, results = bins.read_bins(record["source"]), []
            context.progress("Calculated Poisson pairs for " + name, 0, len(signals), "pairs", True)
            for number, signal in enumerate(signals, 1):
                results.extend(kernels.calculate_poisson_peaks(frame[frame["D3U_Pair"] == signal], signal, "D3U",
                    "D3U_Count", "D3U_Density_Per_Mb", local_radius_bins=config["analysis"]["local_radius_bins"]))
                # results.extend(calculate_peak_statistics_for_signal(..., signal_type="Colony"))
                context.progress("Calculated Poisson pairs for " + name, number, len(signals), "pairs", True)
            return save_table(folder, name + "_Poisson.csv", pd.DataFrame(results, columns=kernels.NUMERIC_COLUMNS))
        path = checkpoint(context, "tests-" + name, numeric_recipe(context, config, record), produce_numbers,
                          lambda paths: len(paths) == 1 and valid_table(paths[0], kernels.NUMERIC_COLUMNS, keys), number_share)[0]
        number_paths.append(path)
        numeric = read_table(path)
        peaks = numeric[KEYS + ["Peak_Bin_Start", "Peak_Bin_End"]].to_dict(orient="records")
        selected_bands = (bands[bands["Chromosome"] == label].to_dict(orient="records") if bands is not None else [])
        recipe = {"role": "poisson-annotation", "chromosome": name, "length": record["length"],
                  "peaks": peaks, "bands": selected_bands, **annotation_settings(config)}
        def produce_annotation(folder):
            rows = [{**{key: peak[key] for key in KEYS}, **legacy.get_peak_region_annotation(label,
                     peak["Peak_Bin_Start"], peak["Peak_Bin_End"], record["length"], bands,
                     telomere_radius_bp=config["analysis"]["telomere_radius_bp"],
                     pericentromere_radius_bp=config["analysis"]["pericentromere_radius_bp"])} for peak in peaks]
            return save_table(folder, name + "_Peak_Annotations.csv", pd.DataFrame(rows, columns=KEYS + kernels.ANNOTATION_COLUMNS))
        path = checkpoint(context, "annotation-" + name, recipe, produce_annotation,
                          lambda paths: len(paths) == 1 and valid_table(paths[0], KEYS + kernels.ANNOTATION_COLUMNS, keys), annotation_share)[0]
        annotation_paths.append(path)

    def unit(name, recipe, filename, columns, calculate, share):
        return checkpoint(context, name, {**method_id(), **recipe},
            lambda folder: save_table(folder, filename, calculate()),
            lambda paths: len(paths) == 1 and valid_table(paths[0], columns), share)[0]

    def make_summary():
        rows = [kernels.summarize_pair(bins.read_bins(pair_sources[signal]), signal) for signal in signals] if records else []
        return pd.DataFrame(rows, columns=kernels.SUMMARY_COLUMNS).sort_values("D3U_Pair").reset_index(drop=True)
    summary = unit("summary", {"role": "poisson-summary", "sources": [identity(context, pair_sources[s]) for s in signals]},
                   "Pair_Summary.csv", kernels.SUMMARY_COLUMNS, make_summary, base_share)

    def make_bh():
        frame = pd.concat([read_table(p) for p in number_paths], ignore_index=True) if number_paths else pd.DataFrame(columns=kernels.NUMERIC_COLUMNS)
        return correct_bh(ordered_peaks(frame))
    bh = unit("bh", {"role": "poisson-global-bh", "sources": [identity(context, p) for p in number_paths],
                     "numeric": numeric_settings(config)}, "Poisson_BH.csv", kernels.NUMERIC_COLUMNS + kernels.Q_COLUMNS, make_bh, number_share)

    def merge_annotations():
        frame = read_table(bh)
        annotations = (pd.concat([read_table(p) for p in annotation_paths], ignore_index=True) if annotation_paths
                       else pd.DataFrame(columns=KEYS + kernels.ANNOTATION_COLUMNS))
        if frame.empty:
            return pd.DataFrame(columns=kernels.PEAK_COLUMNS)
        return ordered_peaks(frame.merge(annotations, on=KEYS, how="left", validate="one_to_one"))[kernels.PEAK_COLUMNS]
    peaks = unit("peaks", {"role": "poisson-annotated-peaks", "bh": identity(context, bh),
                 "annotations": [identity(context, p) for p in annotation_paths]}, "Per_Chromosome_Peak_Statistics.csv",
                 kernels.PEAK_COLUMNS, merge_annotations, number_share and annotation_share)
    alpha = config["analysis"]["alpha"]
    significant = unit("significant", {"role": "poisson-significance", "peaks": identity(context, peaks), "alpha": alpha},
                       "Significant_Peaks_Poisson_FDR_%s.csv" % str(alpha).replace(".", "_"), kernels.PEAK_COLUMNS,
                       lambda: significant_peaks(read_table(peaks), alpha), number_share and annotation_share and alpha == .05)

    report_settings = {key: config["analysis"][key] for key in config["analysis"]}
    text = ("D3U Poisson statistics\n" + "\n".join("%s: %s" % item for item in report_settings.items())
            + "\nChromosomes: " + ",".join(r["chromosome"] for r in records)
            + "\nSignals: " + ",".join(signals)
            + "\n" + ("No analyzable chromosomes; no tests performed.\n" if not records else "")
            + "One highest-density peak per pair/chromosome; ties: count, then earliest bin.\n"
            + "Poisson p=P(X>=observed); local background excludes the peak; actual bin lengths are used.\n"
            + "No neighbors: lambda=0; positive count p=0, zero count p=1 (legacy behavior).\n"
            + "BH covers all D3U Poisson peaks together, excluding colony tests; q<=alpha is significant.\n"
            + "Both Poisson q columns coincide with only D3U. Means include zero bins and are unweighted.\n"
            + "Region priority: centromeric, p_terminal, q_terminal, p_pericentromeric, q_pericentromeric, internal.\n"
            + "Centromeres use acen bands, edge distances and legacy missing-acen behavior.\n"
            + "A maximum is selected before testing; reproducing legacy scores does not establish post-selection inferential validity.\n"
            + "Files: Pair_Summary.csv; Per_Chromosome_Peak_Statistics.csv; Significant_Peaks_Poisson_FDR_<alpha>.csv.\n")
    # Preserved report fields: Minimum colony members; Empirical_Local_One_Sided_P;
    # Empirical_Local_Q_Global_BH; Empirical_Local_Q_By_Signal_BH.
    def produce_report(folder):
        (folder / "README_Statistics_Analysis.txt").write_text(text, encoding="utf-8")
        return ["README_Statistics_Analysis.txt"]
    report = checkpoint(context, "report", {"role": "poisson-report", "text": text, **method_id()}, produce_report,
                        lambda paths: len(paths) == 1 and paths[0].read_text(encoding="utf-8") == text,
                        number_share and annotation_share and alpha == .05)[0]
    json_unit(context, "statistics-index", "d3u_statistics.json", {"contract": CONTRACT, "alpha": alpha,
        "no_tests": not records, "test_count": len(records) * len(signals),
        "tables": [{"family": kind, "location": location_for(path, context.runner.root, context.runner.cache)}
                   for kind, path in (("summary", summary), ("peaks", peaks), ("significant", significant), ("report", report))]})


def finish_statistics(context, config, receipt):
    atomic_json(context.runner.path("d3u_statistics.json"), manifest(context, receipt, "d3u_statistics.json"))


def hide_disabled_statistics(context, config, receipt):
    target = context.runner.path("d3u_statistics.json")
    if not config["outputs"]["statistics"] and target.is_file() and read_json(target).get("contract") == CONTRACT:
        target.unlink()
