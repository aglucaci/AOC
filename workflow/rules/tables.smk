###############################################################################
# Parse HyPhy JSON into per-partition tables (+ FEL/MEME figures), then merge.
# Original HyPhy JSON files are left untouched.
###############################################################################

def _selection_json(method):
    return os.path.join(str(OUTROOT), "{sample}", "selection", "part{part}", f"{method}.json")


def _partition_viz(method, ext):
    return os.path.join(str(OUTROOT), "{sample}", "visualizations", "part{part}", "{sample}.part{part}." + method + ext)


rule PlotFEL_partition:
    input:
        json=_selection_json("FEL")
    output:
        output_csv=os.path.join(str(OUTROOT), "{sample}", "tables", "part{part}", "{sample}.part{part}.AOC.FEL_Results.csv"),
        output_png=_partition_viz("FEL", ".png"),
        output_svg=_partition_viz("FEL", ".svg"),
        output_figureLegend=_partition_viz("FEL", ".figure_legend.txt")
    log:
        os.path.join(LOGDIR, "PlotFEL_partition.{sample}.part{part}.log")
    run:
        df = aoc_parsers.fel_site_table(read_json(input.json))
        write_csv(df, output.output_csv)
        aoc_plots.save_chart(aoc_plots.fel_partition_chart(df, wildcards.sample, wildcards.part),
                             svg_path=output.output_svg, png_path=output.output_png, scale=2)
        write_text(output.output_figureLegend, aoc_plots.fel_legend(df, wildcards.sample, wildcards.part))

rule PlotMEME_partition:
    input:
        json=_selection_json("MEME")
    output:
        output_csv=os.path.join(str(OUTROOT), "{sample}", "tables", "part{part}", "{sample}.part{part}.AOC.MEME_Results.csv"),
        output_png=_partition_viz("MEME", ".png"),
        output_svg=_partition_viz("MEME", ".svg"),
        output_figureLegend=_partition_viz("MEME", ".figure_legend.txt")
    log:
        os.path.join(LOGDIR, "PlotMEME_partition.{sample}.part{part}.log")
    run:
        df = aoc_parsers.meme_site_table(read_json(input.json))
        write_csv(df, output.output_csv)
        aoc_plots.save_chart(aoc_plots.meme_partition_chart(df, wildcards.sample, wildcards.part),
                             svg_path=output.output_svg, png_path=output.output_png, scale=2)
        write_text(output.output_figureLegend, aoc_plots.meme_legend(df, wildcards.sample, wildcards.part))

rule TableABSREL_partition:
    input:
        json=_selection_json("ABSREL")
    output:
        csv=os.path.join(str(OUTROOT), "{sample}", "tables", "part{part}", "{sample}.part{part}.AOC.ABSREL_Results.csv")
    log:
        os.path.join(LOGDIR, "TableABSREL_partition.{sample}.part{part}.log")
    run:
        write_csv(aoc_parsers.absrel_table(read_json(input.json), wildcards.sample, wildcards.part), output.csv)

rule TableBUSTEDS_MH_partition:
    input:
        json=_selection_json("BUSTEDS-MH")
    output:
        csv=os.path.join(str(OUTROOT), "{sample}", "tables", "part{part}", "{sample}.part{part}.AOC.BUSTEDS-MH_Results.csv")
    log:
        os.path.join(LOGDIR, "TableBUSTEDS_MH_partition.{sample}.part{part}.log")
    run:
        write_csv(aoc_parsers.busted_mh_table(read_json(input.json), wildcards.sample, wildcards.part), output.csv)

rule TableRELAX_partition:
    input:
        json=_selection_json("RELAX")
    output:
        csv=os.path.join(str(OUTROOT), "{sample}", "tables", "part{part}", "{sample}.part{part}.AOC.RELAX_Results.csv")
    log:
        os.path.join(LOGDIR, "TableRELAX_partition.{sample}.part{part}.log")
    run:
        write_csv(aoc_parsers.relax_table(read_json(input.json), wildcards.sample, wildcards.part), output.csv)

rule TableCFEL_partition:
    input:
        json=_selection_json("CFEL")
    output:
        csv=os.path.join(str(OUTROOT), "{sample}", "tables", "part{part}", "{sample}.part{part}.AOC.CFEL_Results.csv")
    log:
        os.path.join(LOGDIR, "TableCFEL_partition.{sample}.part{part}.log")
    run:
        write_csv(aoc_parsers.cfel_table(read_json(input.json), wildcards.sample, wildcards.part), output.csv)

###############################################################################
# Merge per-partition tables (FEL/MEME adjusted p-values stay partition-scoped)
###############################################################################

_ALL_DONE = os.path.join(str(OUTROOT), "{sample}", "selection", "ALL_PARTITIONS.done")


def _partition_tables(method):
    return lambda wc: [partition_table(wc.sample, part, method) for part in _parts_for_sample(wc)]


rule MergeFELCSVs:
    input:
        all_done=_ALL_DONE,
        fel_csvs=_partition_tables("FEL")
    output:
        merged_csv=os.path.join(str(OUTROOT), "{sample}", "tables", "{sample}.AOC.merged_FEL_Results.csv")
    log:
        os.path.join(LOGDIR, "MergeFELCSVs.{sample}.log")
    run:
        write_csv(aoc_tables.merge_site_tables(input.fel_csvs, wildcards.sample, ".AOC.FEL_Results.csv"), output.merged_csv)

rule MergeMEMECSVs:
    input:
        all_done=_ALL_DONE,
        meme_csvs=_partition_tables("MEME")
    output:
        merged_csv=os.path.join(str(OUTROOT), "{sample}", "tables", "{sample}.AOC.merged_MEME_Results.csv")
    log:
        os.path.join(LOGDIR, "MergeMEMECSVs.{sample}.log")
    run:
        write_csv(aoc_tables.merge_site_tables(input.meme_csvs, wildcards.sample, ".AOC.MEME_Results.csv"), output.merged_csv)

rule MergeABSRELCSVs:
    input:
        all_done=_ALL_DONE,
        csvs=_partition_tables("ABSREL")
    output:
        merged_csv=os.path.join(str(OUTROOT), "{sample}", "tables", "{sample}.AOC.merged_ABSREL_Results.csv")
    log:
        os.path.join(LOGDIR, "MergeABSRELCSVs.{sample}.log")
    run:
        write_csv(aoc_tables.concat_tables(input.csvs), output.merged_csv)

rule MergeBUSTEDS_MH_CSVs:
    input:
        all_done=_ALL_DONE,
        csvs=_partition_tables("BUSTEDS-MH")
    output:
        merged_csv=os.path.join(str(OUTROOT), "{sample}", "tables", "{sample}.AOC.merged_BUSTEDS-MH_Results.csv")
    log:
        os.path.join(LOGDIR, "MergeBUSTEDS_MH_CSVs.{sample}.log")
    run:
        write_csv(aoc_tables.concat_tables(input.csvs), output.merged_csv)

rule MergeRELAXCSVs:
    input:
        all_done=_ALL_DONE,
        csvs=_partition_tables("RELAX")
    output:
        merged_csv=os.path.join(str(OUTROOT), "{sample}", "tables", "{sample}.AOC.merged_RELAX_Results.csv")
    log:
        os.path.join(LOGDIR, "MergeRELAXCSVs.{sample}.log")
    run:
        write_csv(aoc_tables.concat_tables(input.csvs), output.merged_csv)

rule MergeCFELCSVs:
    input:
        all_done=_ALL_DONE,
        csvs=_partition_tables("CFEL")
    output:
        merged_csv=os.path.join(str(OUTROOT), "{sample}", "tables", "{sample}.AOC.merged_CFEL_Results.csv")
    log:
        os.path.join(LOGDIR, "MergeCFELCSVs.{sample}.log")
    run:
        write_csv(aoc_tables.concat_tables(input.csvs), output.merged_csv)
