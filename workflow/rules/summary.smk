###############################################################################
# Summaries: merged figures, selection overview, executive summary
###############################################################################

rule PlotFELMerge:
    input:
        merged_csv=rules.MergeFELCSVs.output.merged_csv
    output:
        output_png=os.path.join(str(OUTROOT), "{sample}", "visualizations", "{sample}.FEL.merged.png"),
        output_svg=os.path.join(str(OUTROOT), "{sample}", "visualizations", "{sample}.FEL.merged.svg")
    log:
        os.path.join(LOGDIR, "PlotFELMerge.{sample}.log")
    run:
        chart = aoc_plots.fel_merged_chart(pd.read_csv(input.merged_csv), wildcards.sample)
        aoc_plots.save_chart(chart, svg_path=output.output_svg, png_path=output.output_png, scale=2)

rule PlotMEMEMerge:
    input:
        merged_csv=rules.MergeMEMECSVs.output.merged_csv
    output:
        output_png=os.path.join(str(OUTROOT), "{sample}", "visualizations", "{sample}.MEME.merged.png"),
        output_svg=os.path.join(str(OUTROOT), "{sample}", "visualizations", "{sample}.MEME.merged.svg")
    log:
        os.path.join(LOGDIR, "PlotMEMEMerge.{sample}.log")
    run:
        chart = aoc_plots.meme_merged_chart(pd.read_csv(input.merged_csv), wildcards.sample)
        aoc_plots.save_chart(chart, svg_path=output.output_svg, png_path=output.output_png, scale=2)


def _overview_inputs_for_sample(wc):
    outs = [merged_table(wc.sample, "FEL"), merged_table(wc.sample, "MEME")]
    for part in _parts_for_sample(wc):
        for test in ["ABSREL", "BUSTEDS-MH", "RELAX", "CFEL"]:
            outs.append(os.path.join(selection_part_dir(wc.sample, part), f"{test}.json"))
    return outs


rule SelectionOverviewTable:
    input:
        _overview_inputs_for_sample
    output:
        csv=os.path.join(str(OUTROOT), "{sample}", "tables", "{sample}.selection_overview.csv")
    log:
        os.path.join(LOGDIR, "SelectionOverviewTable.{sample}.log")
    run:
        out = aoc_tables.selection_overview(wildcards.sample, input[0], input[1], input[2:])
        write_csv(out, output.csv)

rule executive_summary:
    input:
        fel=rules.MergeFELCSVs.output.merged_csv,
        meme=rules.MergeMEMECSVs.output.merged_csv,
        fel_plot=rules.PlotFELMerge.output.output_png,
        meme_plot=rules.PlotMEMEMerge.output.output_png,
        overview=rules.SelectionOverviewTable.output.csv
    output:
        html=os.path.join(str(OUTROOT), "{sample}", "summary", "executive_summary.html")
    log:
        os.path.join(LOGDIR, "executive_summary.{sample}.log")
    run:
        write_text(output.html, aoc_report.executive_summary_html(
            wildcards.sample, input.fel, input.meme, input.overview))
