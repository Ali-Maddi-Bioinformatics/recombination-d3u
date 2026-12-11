"""S06: legacy statistics bins, without executing colony calculations."""

import hashlib
from pathlib import Path

from recombination.analysis.d3u_pipeline import checkpoint, identity
from recombination.core.artifact_refs import location_for, resolve_location
from recombination.core.pipeline_runner import StageError, digest, atomic_json
from recombination.reference.reference_preparation import parent_manifest, json_unit, manifest
from recombination.reference.reference_io import canonical_name, read_lengths
from recombination.legacy.statistics_analysis import (
    build_complete_bin_table, standardize_chromosome_name, chromosome_sort_key,
)

CONTRACT = "legacy-statistics-bins-v1-no-colony"
COLUMNS = ["D3U_Pair", "Chromosome_Name", "Chromosome_Size", "Bin_Index",
           "Bin_Start", "Bin_End", "Bin_Length", "Bin_Center", "D3U_Count",
           "D3U_Density_Per_Mb"]
# COLUMNS += ["Colony_Count", "Colony_Density_Per_Mb"]


def settings(config):
    import pandas as pd
    import numpy as np
    from recombination.legacy import statistics_analysis
    return {"contract": CONTRACT, "bin_size_bp": config["analysis"]["bin_size_bp"],
            "include_chr_m": False, "pandas": pd.__version__, "numpy": np.__version__,
            "implementation": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
            "legacy_helpers": hashlib.sha256(Path(statistics_analysis.__file__).read_bytes()).hexdigest()}


def shared_policy(config, root):
    # Keep existing S01-S05 policy/code fingerprints unchanged.
    from recombination.reference.cache_policy import stage_policy, standard_asset
    if config["analysis"]["bin_size_bp"] != 1_000_000:
        return None
    selected = stage_policy("S05", config, root)
    if selected is None or standard_asset(config, root, "chromosome_sizes") is None:
        return None
    return {**selected, **settings(config)}


def input_plan(context, config):
    """Use prepared S03 lengths and S05 pair maps, including hidden exports."""
    root, cache = context.runner.root, context.runner.cache
    candidates = [a for a in context.runner.state["stages"]["S03"]["artifacts"]
                  if context.runner.artifact_name(a) == "chromosome_lengths.csv"]
    if len(candidates) != 1:
        raise StageError("S06 requires one validated prepared chromosome-length table.")
    lengths = read_lengths(context.runner.resolve_artifact(candidates[0]), config["reference"]["species"])
    names = [canonical_name(c, config["reference"]["species"]) for c in config["chromosomes"]]
    names = sorted((name for name in names if name != "chrM"), key=chromosome_sort_key)
    maps = parent_manifest(context, "S05", "d3u_maps.json")
    rows = []
    for name in names:
        if name not in lengths:
            raise StageError("S06 chromosome length is missing for " + name + ".")
        sources = sorted((item for item in maps["tables"]
                          if item["family"] == "paired" and item["chromosome"] == name),
                         key=lambda item: item["signal"])
        if not sources or len({item["signal"] for item in sources}) != len(sources):
            raise StageError("S06 paired chromosome maps are missing or ambiguous.")
        rows.append({"chromosome": name, "length": lengths[name],
                     "signals": [(item["signal"], resolve_location(item["location"], root, cache)) for item in sources]})
    # An explicitly chrM-only run produces empty tables rather than inventing nuclear chromosomes.
    from recombination.analysis.d3u_pipeline import groups
    signals = groups(maps["motifs"])[1]
    if any([key for key, _ in row["signals"]] != signals for row in rows):
        raise StageError("S06 paired-map selection disagrees with the S05 signal contract.")
    return rows, signals


def chromosome_recipe(context, config, record):
    return {"role": "d3u-bin-chromosome", "chromosome": record["chromosome"],
            "length": record["length"], "sources": [[key, identity(context, path)] for key, path in record["signals"]],
            **settings(config)}


def count_pair(d3u_map_df, base_bins_df, base_str, bin_size):
    """Retain build_pair_bin_counts' D3U mathematics and output ordering."""
    import numpy as np
    d3u_df = d3u_map_df.copy()
    d3u_df["D3U_Bin_Median"] = ((d3u_df["Start_Locus"] + d3u_df["End_Locus"]) // 2).astype(np.int64)
    d3u_df["Bin_Index"] = ((d3u_df["D3U_Bin_Median"] - 1) // bin_size).astype(np.int64)
    d3u_counts = d3u_df.groupby(["Chromosome_Name", "Bin_Index"]).size().reset_index(name="D3U_Count")
    # colony_map = build_colony_map(d3u_map_df, min_colony_members=min_colony_members)
    # colony_map["Bin_Index"] = ((colony_map["Colony_Bin_Median"] - 1) // bin_size).astype(np.int64)
    # colony_counts = colony_map.groupby(["Chromosome_Name", "Bin_Index"]).size().reset_index(name="Colony_Count")
    pair_bins = base_bins_df.merge(d3u_counts, on=["Chromosome_Name", "Bin_Index"], how="left")
    # pair_bins = pair_bins.merge(colony_counts, on=["Chromosome_Name", "Bin_Index"], how="left")
    pair_bins["D3U_Count"] = pair_bins["D3U_Count"].fillna(0).astype(np.int64)
    # pair_bins["Colony_Count"] = pair_bins["Colony_Count"].fillna(0).astype(np.int64)
    pair_bins["D3U_Density_Per_Mb"] = pair_bins["D3U_Count"] * (1_000_000 / pair_bins["Bin_Length"])
    # pair_bins["Colony_Density_Per_Mb"] = pair_bins["Colony_Count"] * (1_000_000 / pair_bins["Bin_Length"])
    pair_bins["D3U_Pair"] = base_str
    if int(pair_bins["D3U_Count"].sum()) != len(d3u_df):
        raise StageError("A D3U midpoint falls outside the prepared chromosome bins.")
    return pair_bins[COLUMNS].copy()


def base_table(records, bin_size):
    import pandas as pd
    sizes = pd.DataFrame([{"Chromosome": standardize_chromosome_name(r["chromosome"]), "Size": r["length"]}
                          for r in records], columns=["Chromosome", "Size"])
    # The legacy helper has no columns on empty input; supply its normal schema.
    frame = build_complete_bin_table(sizes, bin_size)
    return frame.reindex(columns=COLUMNS[1:8])


def valid_bins(path, records, signals, bin_size):
    import pandas as pd
    import numpy as np
    try:
        frame = read_bins(path)
        if list(frame.columns) != COLUMNS:
            return False
        base = base_table(records, bin_size)
        expected = pd.concat([base.assign(D3U_Pair=signal) for signal in signals], ignore_index=True)
        keys = COLUMNS[:8]
        if len(frame) != len(expected):
            return False
        if frame.empty:
            return True
        if not frame[keys].reset_index(drop=True).equals(expected[keys].reset_index(drop=True)):
            return False
        counts = frame["D3U_Count"]
        return bool(counts.notna().all() and (counts >= 0).all() and (counts == counts.astype("int64")).all()
                    and np.isfinite(frame["D3U_Density_Per_Mb"]).all()
                    and np.allclose(frame["D3U_Density_Per_Mb"], counts * (1_000_000 / frame["Bin_Length"]), rtol=1e-12, atol=0))
    except (OSError, ValueError, TypeError, KeyError, OverflowError):
        return False


def read_bins(path):
    import pandas as pd
    # Checkpoint transport must not round legacy density floats before integration.
    return pd.read_csv(path, float_precision="round_trip")


def build_bins(context, config):
    import pandas as pd
    records, signals = input_plan(context, config)
    width = config["analysis"]["bin_size_bp"]
    registered, tables = [], []
    for record in records:
        name = record["chromosome"]
        def produce(folder):
            base, frames = base_table([record], width), []
            context.progress("Counted D3U bin signals for " + name, 0, len(signals), "signals", True)
            for number, (signal, source) in enumerate(record["signals"], 1):
                context.progress("Reading paired map for " + name + " " + signal, force=True)
                frame = pd.read_csv(source, usecols=["Chromosome_Name", "Start_Locus", "End_Locus"],
                                    dtype={"Chromosome_Name": str, "Start_Locus": "int64", "End_Locus": "int64"})
                frame["Chromosome_Name"] = frame["Chromosome_Name"].map(standardize_chromosome_name)
                frames.append(count_pair(frame, base, signal, width))
                context.progress("Counted D3U bin signals for " + name, number, len(signals), "signals", True)
            filename = name + "_D3U_Bins.csv"
            pd.concat(frames, ignore_index=True).to_csv(folder / filename, index=False, encoding="utf-8-sig")
            return [filename]
        paths = checkpoint(context, "maps-" + name, chromosome_recipe(context, config, record), produce,
                           lambda paths: len(paths) == 1 and valid_bins(paths[0], [record], signals, width))
        registered.append((record, paths[0]))
        tables.append({"family": "chromosome", "chromosome": name,
                       "location": location_for(paths[0], context.runner.root, context.runner.cache)})
    for signal in signals + [None]:
        selected = [signal] if signal is not None else signals
        recipe = {"role": "d3u-bin-integrated", "output": "pair" if signal is not None else "all_pairs",
                  "sources": [identity(context, path) for _, path in registered],
                  "signals": selected, **settings(config)}
        def produce(folder):
            # Pair-major, chromosome-sorted order matches legacy analyze().
            frames = []
            for key in selected:
                for _, source in registered:
                    frame = read_bins(source)
                    frames.append(frame[frame["D3U_Pair"] == key])
            frame = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame(columns=COLUMNS)
            from recombination.legacy.statistics_analysis import safe_filename
            filename = ("Complete_1Mb_Bin_Counts_" + safe_filename(signal) + ".csv" if signal is not None
                        else "All_Pairs_Complete_1Mb_Bin_Counts.csv")
            # Keep familiar legacy basenames; actual width is recorded in the index/rows.
            frame.to_csv(folder / filename, index=False, encoding="utf-8-sig")
            return [filename]
        paths = checkpoint(context, "integrated-" + digest(signal)[:16], recipe, produce,
                           lambda paths: len(paths) == 1 and valid_bins(paths[0], records, selected, width))
        tables.append({"family": "pair" if signal is not None else "all_pairs", "signal": signal,
                       "location": location_for(paths[0], context.runner.root, context.runner.cache)})
    json_unit(context, "bin-index", "d3u_bins.json", {"contract": CONTRACT, "bin_size_bp": width,
              "include_chr_m": False, "signals": signals, "chromosomes": [r["chromosome"] for r in records], "tables": tables})


def finish_bins(context, config, receipt):
    atomic_json(context.runner.path("d3u_bins.json"), manifest(context, receipt, "d3u_bins.json"))


def hide_disabled_bins(context, config, receipt):
    """Remove only this export index when neither statistics nor plots is requested."""
    from recombination.core.pipeline_runner import read_json
    target = context.runner.path("d3u_bins.json")
    if not (config["outputs"]["statistics"] or config["outputs"]["circos"]) and target.is_file():
        if read_json(target).get("contract") == CONTRACT:
            target.unlink()
