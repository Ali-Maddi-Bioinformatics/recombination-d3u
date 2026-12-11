"""S07 numerical kernels copied from legacy statistics; disabled work stays commented.

Poisson behavior, including the zero-background case, is intentionally unchanged.
Annotations are computed separately through the preserved legacy helper.
"""

from pathlib import Path
from typing import Dict, List, Optional
import numpy as np
import pandas as pd
from recombination.legacy.statistics_analysis import poisson_upper_tail, chromosome_sort_key, standardize_chromosome_name
# from recombination.legacy.statistics_analysis import empirical_upper_tail, build_colony_map

# Preserved Empirical kernel for the later manuscript; not executed in S07.
# def empirical_upper_tail(observed_density: float, background_density: pd.Series) -> float:
#     clean_bg = background_density.dropna()
#     n = int(clean_bg.shape[0])
#     if n == 0:
#         return float("nan")
#     return float((1 + (clean_bg >= observed_density).sum()) / (1 + n))

NUMERIC_COLUMNS = ['D3U_Pair', 'Signal_Type', 'Chromosome', 'Peak_Bin_Index', 'Peak_Bin_Start', 'Peak_Bin_End', 'Peak_Bin_Length', 'Observed_Count', 'Observed_Density_Per_Mb', 'Expected_Count_Local_Lambda', 'Local_Background_Radius_Bins', 'Local_Background_N_Bins', 'Local_Background_Total_Count', 'Local_Background_Total_Bp', 'Local_Mean_Count_Per_Bin', 'Local_Median_Count_Per_Bin', 'Local_Mean_Density_Per_Mb', 'Local_Median_Density_Per_Mb', 'Fold_Over_Expected_Count_Plus1', 'Log2_Fold_Over_Expected_Count_Plus1', 'Fold_Over_Local_Mean_Density_Plus1', 'Log2_Fold_Over_Local_Mean_Density_Plus1', 'Chromosome_Median_Count_Per_Bin', 'Chromosome_Mean_Count_Per_Bin', 'Chromosome_Median_Density_Per_Mb', 'Chromosome_Mean_Density_Per_Mb', 'Poisson_Local_One_Sided_P']
ANNOTATION_COLUMNS = ['Region_Class', 'Peak_Chromosome_Arm', 'Peak_Center_Position', 'Peak_Center_Percent_Chromosome', 'Distance_From_Chromosome_Start_Bp', 'Distance_From_Chromosome_End_Bp', 'Distance_To_P_Telomere_Bp', 'Distance_To_Q_Telomere_Bp', 'Nearest_Telomere', 'Distance_To_Nearest_Telomere_Bp', 'Centromere_Annotation_Available', 'Centromere_Start', 'Centromere_End', 'Centromere_Center', 'Peak_Overlaps_Centromere', 'Nearest_Centromere_Boundary', 'Distance_To_Centromere_Bp', 'Distance_Peak_Center_To_Centromere_Center_Bp', 'Signed_Peak_Center_From_Centromere_Center_Bp', 'Nearest_Chromosomal_Landmark', 'Distance_To_Nearest_Chromosomal_Landmark_Bp', 'Telomere_Radius_Bp', 'Pericentromere_Radius_Bp']
SUMMARY_COLUMNS = ['D3U_Pair', 'Total_D3U_Count', 'Median_D3U_Density_Per_Mb', 'Mean_D3U_Density_Per_Mb', 'Max_D3U_Density_Per_Mb', 'Max_D3U_Count', 'Max_D3U_Chromosome', 'Max_D3U_Bin_Index', 'Max_D3U_Bin_Start', 'Max_D3U_Bin_End']
Q_COLUMNS = ["Poisson_Local_Q_Global_BH", "Poisson_Local_Q_By_Signal_BH"]
# Q_COLUMNS += ["Empirical_Local_Q_Global_BH", "Empirical_Local_Q_By_Signal_BH"]
PEAK_COLUMNS = NUMERIC_COLUMNS[:3] + ANNOTATION_COLUMNS + NUMERIC_COLUMNS[3:] + Q_COLUMNS


def summarize_pair(pair_bins_df: pd.DataFrame, base_str: str) -> Dict[str, object]:
    d3u_peak = pair_bins_df.sort_values(
        ["D3U_Density_Per_Mb", "D3U_Count", "Chromosome_Name", "Bin_Index"],
        ascending=[False, False, True, True],
    ).iloc[0]

    # colony_peak = pair_bins_df.sort_values(
    # ["Colony_Density_Per_Mb", "Colony_Count", "Chromosome_Name", "Bin_Index"],
    # ascending=[False, False, True, True],
    # ).iloc[0]

    return {
        "D3U_Pair": base_str,
        "Total_D3U_Count": int(pair_bins_df["D3U_Count"].sum()),
        # "Total_Colony_Count": int(colony_map_df.shape[0]),
        "Median_D3U_Density_Per_Mb": float(pair_bins_df["D3U_Density_Per_Mb"].median()),
        "Mean_D3U_Density_Per_Mb": float(pair_bins_df["D3U_Density_Per_Mb"].mean()),
        "Max_D3U_Density_Per_Mb": float(d3u_peak["D3U_Density_Per_Mb"]),
        "Max_D3U_Count": int(d3u_peak["D3U_Count"]),
        "Max_D3U_Chromosome": d3u_peak["Chromosome_Name"],
        "Max_D3U_Bin_Index": int(d3u_peak["Bin_Index"]),
        "Max_D3U_Bin_Start": int(d3u_peak["Bin_Start"]),
        "Max_D3U_Bin_End": int(d3u_peak["Bin_End"]),
        # "Median_Colony_Density_Per_Mb": float(pair_bins_df["Colony_Density_Per_Mb"].median()),
        # "Mean_Colony_Density_Per_Mb": float(pair_bins_df["Colony_Density_Per_Mb"].mean()),
        # "Max_Colony_Density_Per_Mb": float(colony_peak["Colony_Density_Per_Mb"]),
        # "Max_Colony_Count": int(colony_peak["Colony_Count"]),
        # "Max_Colony_Chromosome": colony_peak["Chromosome_Name"],
        # "Max_Colony_Bin_Index": int(colony_peak["Bin_Index"]),
        # "Max_Colony_Bin_Start": int(colony_peak["Bin_Start"]),
        # "Max_Colony_Bin_End": int(colony_peak["Bin_End"]),
    }


def calculate_poisson_peaks(
    pair_bins_df: pd.DataFrame,
    base_str: str,
    signal_type: str,
    count_column: str,
    density_column: str,
    local_radius_bins: int = 5,
    cytobands_df: Optional[pd.DataFrame] = None,
    telomere_radius_bp: int = 1_000_000,
    pericentromere_radius_bp: int = 5_000_000,
) -> List[Dict[str, object]]:
    records = []
    chromosomes = sorted(pair_bins_df["Chromosome_Name"].unique().tolist(), key=chromosome_sort_key)

    for chromosome in chromosomes:
        chr_df = pair_bins_df[pair_bins_df["Chromosome_Name"] == chromosome].copy()
        chr_df = chr_df.sort_values("Bin_Index").reset_index(drop=True)
        if chr_df.empty:
            continue

        peak_row = chr_df.sort_values(
            [density_column, count_column, "Bin_Index"],
            ascending=[False, False, True],
        ).iloc[0]

        peak_bin_index = int(peak_row["Bin_Index"])
        background_mask = (
            (chr_df["Bin_Index"] >= peak_bin_index - local_radius_bins)
            & (chr_df["Bin_Index"] <= peak_bin_index + local_radius_bins)
            & (chr_df["Bin_Index"] != peak_bin_index)
        )
        background_df = chr_df[background_mask].copy()

        observed_count = int(peak_row[count_column])
        observed_density = float(peak_row[density_column])
        target_bin_length = int(peak_row["Bin_Length"])

        background_total_count = int(background_df[count_column].sum()) if not background_df.empty else 0
        background_total_bp = int(background_df["Bin_Length"].sum()) if not background_df.empty else 0
        background_n_bins = int(background_df.shape[0])

        if background_total_bp > 0:
            local_rate_per_bp = background_total_count / background_total_bp
            expected_lambda = local_rate_per_bp * target_bin_length
            local_mean_density_per_mb = local_rate_per_bp * 1_000_000
            local_mean_count_per_bin = background_total_count / background_n_bins if background_n_bins > 0 else float("nan")
            local_median_count_per_bin = float(background_df[count_column].median()) if background_n_bins > 0 else float("nan")
            local_median_density_per_mb = float(background_df[density_column].median()) if background_n_bins > 0 else float("nan")
            poisson_p = poisson_upper_tail(observed_count, expected_lambda)
            # empirical_p = empirical_upper_tail(observed_density, background_df[density_column])
        else:
            expected_lambda = 0.0
            local_mean_density_per_mb = 0.0
            local_mean_count_per_bin = float("nan")
            local_median_count_per_bin = float("nan")
            local_median_density_per_mb = float("nan")
            poisson_p = poisson_upper_tail(observed_count, expected_lambda)
            # empirical_p = float("nan")

        fold_over_expected = (observed_count + 1.0) / (expected_lambda + 1.0)
        log2_fold_over_expected = float(np.log2(fold_over_expected))
        density_fold_over_local_mean = (observed_density + 1.0) / (local_mean_density_per_mb + 1.0)
        log2_density_fold_over_local_mean = float(np.log2(density_fold_over_local_mean))

        chromosome_median_count = float(chr_df[count_column].median())
        chromosome_mean_count = float(chr_df[count_column].mean())
        chromosome_median_density = float(chr_df[density_column].median())
        chromosome_mean_density = float(chr_df[density_column].mean())

        region_annotation = {}  # Annotation is checkpointed independently.
        # region_annotation = get_peak_region_annotation(
        # chromosome=chromosome,
        # bin_start=int(peak_row["Bin_Start"]),
        # bin_end=int(peak_row["Bin_End"]),
        # chromosome_size=int(peak_row["Chromosome_Size"]),
        # cytobands_df=cytobands_df,
        # telomere_radius_bp=telomere_radius_bp,
        # pericentromere_radius_bp=pericentromere_radius_bp,
        # )

        records.append(
            {
                "D3U_Pair": base_str,
                "Signal_Type": signal_type,
                "Chromosome": chromosome,
                **region_annotation,
                "Peak_Bin_Index": peak_bin_index,
                "Peak_Bin_Start": int(peak_row["Bin_Start"]),
                "Peak_Bin_End": int(peak_row["Bin_End"]),
                "Peak_Bin_Length": target_bin_length,
                "Observed_Count": observed_count,
                "Observed_Density_Per_Mb": observed_density,
                "Expected_Count_Local_Lambda": float(expected_lambda),
                "Local_Background_Radius_Bins": int(local_radius_bins),
                "Local_Background_N_Bins": background_n_bins,
                "Local_Background_Total_Count": background_total_count,
                "Local_Background_Total_Bp": background_total_bp,
                "Local_Mean_Count_Per_Bin": float(local_mean_count_per_bin),
                "Local_Median_Count_Per_Bin": float(local_median_count_per_bin),
                "Local_Mean_Density_Per_Mb": float(local_mean_density_per_mb),
                "Local_Median_Density_Per_Mb": float(local_median_density_per_mb),
                "Fold_Over_Expected_Count_Plus1": float(fold_over_expected),
                "Log2_Fold_Over_Expected_Count_Plus1": log2_fold_over_expected,
                "Fold_Over_Local_Mean_Density_Plus1": float(density_fold_over_local_mean),
                "Log2_Fold_Over_Local_Mean_Density_Plus1": log2_density_fold_over_local_mean,
                "Chromosome_Median_Count_Per_Bin": chromosome_median_count,
                "Chromosome_Mean_Count_Per_Bin": chromosome_mean_count,
                "Chromosome_Median_Density_Per_Mb": chromosome_median_density,
                "Chromosome_Mean_Density_Per_Mb": chromosome_mean_density,
                "Poisson_Local_One_Sided_P": float(poisson_p),
                    # "Empirical_Local_One_Sided_P": float(empirical_p),
            }
        )

    return records


def load_annotations(cytoband_path: Path) -> Optional[pd.DataFrame]:
    if not cytoband_path.exists():
        return None

    cytobands = pd.read_csv(
        cytoband_path,
        sep="\t",
        header=None,
        names=["Chromosome", "ChromosomeStart", "ChromosomeEnd", "Band", "GieStain"],
        comment="#",
        dtype=str,
    )

    cytobands["Chromosome"] = cytobands["Chromosome"].astype(str).str.strip().map(standardize_chromosome_name)
    cytobands["ChromosomeStart"] = pd.to_numeric(cytobands["ChromosomeStart"], errors="coerce")
    cytobands["ChromosomeEnd"] = pd.to_numeric(cytobands["ChromosomeEnd"], errors="coerce")

    cytobands = cytobands.dropna(subset=["Chromosome", "ChromosomeStart", "ChromosomeEnd"]).copy()
    if cytobands.empty:
        return None

    cytobands["ChromosomeStart"] = cytobands["ChromosomeStart"].astype(np.int64) + 1
    cytobands["ChromosomeEnd"] = cytobands["ChromosomeEnd"].astype(np.int64)
    cytobands["Band"] = cytobands["Band"].astype(str).str.strip()
    cytobands["GieStain"] = cytobands["GieStain"].astype(str).str.strip()
    return cytobands
