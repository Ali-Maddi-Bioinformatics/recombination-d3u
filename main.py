import sys

def legacy_main(genome_folder_address, primary_patterns_file_address):
    """Existing post-processing interface, retained during the M1 transition."""
    import circos_plot
    import statistics_analysis

    # str_map_file_address = sys.argv[1]
    # target_str_core = sys.argv[2]
    # target_str_repeat = int(sys.argv[3])

    # final_results_data_path = colonies.process(genome_folder_address, primary_patterns_file_address)
    # print(final_results_data_path)
    # sys.exit(0)
    # circos_plot.plot(genome_folder_address, primary_patterns_file_address, final_results_data_path)

    # circos_plot.plot(genome_folder_address, primary_patterns_file_address, "", "(CT)3-(TC)3")

    BASE_STR_LIST = [
        "(AC)3-(CA)3",
        "(AG)3-(GA)3",
        "(AT)3-(TA)3",
        "(CG)3-(GC)3",
        "(CT)3-(TC)3",
        "(GT)3-(TG)3",
    ]
    circos_plot.plot_batch(genome_folder_address, primary_patterns_file_address, "", BASE_STR_LIST)
    # TARGET_RESULT_SET = "Results_Set_2026_02_16_14_56_49"
    TARGET_RESULT_SET = "Results_Set_2026_11_01_23_42_29"

    stats_outputs = statistics_analysis.analyze(
        genome_folder_address=genome_folder_address,
        base_str_list=BASE_STR_LIST,
        result_set_name=TARGET_RESULT_SET,
        bin_size=1_000_000,
        local_radius_bins=15,
        min_colony_members=3,
        telomere_radius_bp=1_000_000,
        pericentromere_radius_bp=2_500_000,
        alpha=0.05,
    )

    print(stats_outputs)


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    # Public execution now selects a confined workspace run. The old scientific
    # implementation remains available for the later migration, without CLI dispatch.
    from config_cli import main as configuration_main
    return configuration_main(argv)


if __name__ == '__main__':
    sys.exit(main())
