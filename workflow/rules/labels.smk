###############################################################################
# Branch labels -> header map + Test list (only for samples with a labels CSV)
###############################################################################

rule build_header_map_and_test_list:
    input:
        labels=lambda wc: labels_csv_path(wc.sample)
    output:
        map_csv=os.path.join(str(OUTROOT), "{sample}", "{sample}.sequence_header_map.csv"),
        test_txt=os.path.join(str(OUTROOT), "{sample}", "{sample}.test_sequences.txt"),
    log:
        os.path.join(LOGDIR, "build_header_map_and_test_list.{sample}.log")
    run:
        aoc_labels.build_header_map_and_test_list(
            labels_csv=input.labels,
            sample=wildcards.sample,
            map_csv=output.map_csv,
            test_txt=output.test_txt,
            log_path=log_file(log),
            require_test_sequences=config.get("require_test_sequences", False),
        )
