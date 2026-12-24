###############################################################################
# AOC 2.0 outputs: standardized tables, QC, provenance, interactive reports.
# Built from the original HyPhy JSON files; legacy tables are left unchanged.
###############################################################################

STANDARD_DIR = os.path.join(str(OUTROOT), "{sample}", "standard")
PROVENANCE_DIR = os.path.join(str(OUTROOT), "provenance")


def standard_dir(sample):
    return STANDARD_DIR.format(sample=sample)


def _manifest_for_sample(wc):
    seq = sequence_for_sample(wc.sample)
    return checkpoints.parse_gard.get(sequence=seq).output.manifest


def _standard_json_inputs(wc):
    return [os.path.join(selection_part_dir(wc.sample, part), f"{method}.json")
            for part in _parts_for_sample(wc) for method in aoc_standard.METHODS]


def structure_for(sample):
    return aoc_samples.structure_spec(SHEET, sample, BASEDIR)


def structure_dir(sample):
    return os.path.join(str(OUTROOT), sample, "structure")


def _structure_inputs(wc):
    return [os.path.join(structure_dir(wc.sample), "residue_evidence.csv")] if structure_for(wc.sample) else []


rule StructureMap:
    input:
        sites=os.path.join(STANDARD_DIR, "site_selection.csv"),
        macse=lambda wc: rules.macse.output.codons.format(sequence=sequence_for_sample(wc.sample)),
        analysed=lambda wc: rules.remove_duplicates_msa.output.rd.format(sequence=sequence_for_sample(wc.sample)),
        pdb=lambda wc: [p] if (p := structure_for(wc.sample)["pdb"]) else [],
    output:
        evidence=os.path.join(str(OUTROOT), "{sample}", "structure", "residue_evidence.csv"),
        residue_map=os.path.join(str(OUTROOT), "{sample}", "structure", "residue_map.csv"),
        info=os.path.join(str(OUTROOT), "{sample}", "structure", "structure_info.json"),
    log:
        os.path.join(LOGDIR, "StructureMap.{sample}.log")
    run:
        spec = structure_for(wildcards.sample)
        aoc_structure.write_structure_outputs(
            pd.read_csv(input.sites), input.macse, spec["reference"], os.path.dirname(output.evidence),
            pdb_path=spec["pdb"], chain_id=spec["chain"],
            expected_codons=aoc_qc.fasta_stats(input.analysed)[1])

rule SequenceRetention:
    input:
        raw=lambda wc: codon_fasta_path(wc.sequence),
        macse=rules.macse.output.codons,
        cln=rules.cln.output.cln,
        sa=rules.strike_ambigs_msa.output.sa,
        rd=rules.remove_duplicates_msa.output.rd,
        cluster=rules.tn93_cluster.output.cluster_fasta,
    output:
        csv=os.path.join(str(OUTROOT), "sequences", "{sequence}", "{sequence}.retention.csv")
    log:
        os.path.join(LOGDIR, "SequenceRetention.{sequence}.log")
    run:
        write_csv(aoc_qc.sequence_retention(wildcards.sequence, [
            input.raw, input.macse, input.cln, input.sa, input.rd, input.cluster]), output.csv)

rule StandardizedTables:
    input:
        all_done=_ALL_DONE,
        manifest=_manifest_for_sample,
        jsons=_standard_json_inputs,
    output:
        **aoc_standard.standard_table_paths(STANDARD_DIR),
        **(aoc_standard.parquet_output_paths(STANDARD_DIR) if WRITE_PARQUET else {}),
    log:
        os.path.join(LOGDIR, "StandardizedTables.{sample}.log")
    run:
        parts = _parts_for_sample(wildcards)
        paths = {(int(part), method): os.path.join(selection_part_dir(wildcards.sample, part), f"{method}.json")
                 for part in parts for method in aoc_standard.METHODS}
        tables = aoc_standard.build_standard_tables(
            wildcards.sample, read_json(input.manifest), paths, relative_to=str(OUTROOT))
        aoc_standard.write_standard_tables(tables, standard_dir(wildcards.sample), parquet=WRITE_PARQUET)

rule RunProvenance:
    input:
        sheets=[p for p in (SAMPLES_CSV, SEQUENCES_CSV) if os.path.exists(p)],
        fastas=[codon_fasta_path(s) for s in SEQUENCES],
        labels=[labels_csv_path(s) for s in SAMPLES_WITH_LABELS],
    output:
        manifest=os.path.join(PROVENANCE_DIR, "run_manifest.json"),
        software=os.path.join(PROVENANCE_DIR, "software_versions.json"),
        checksums=os.path.join(PROVENANCE_DIR, "input_checksums.tsv"),
    params:
        config=lambda wc: dict(config),
    log:
        os.path.join(LOGDIR, "RunProvenance.log")
    run:
        executables = {"hyphy": HYPHY, "hyphy_mpi": HYPHY_MPI, "mpirun": MPIRUN,
                       "fasttree": FASTTREE, "macse": MACSE_LAUNCHER, "tn93": "tn93"}
        if TREE_BUILDER == "iqtree":
            executables["iqtree"] = IQTREE
        repo = str(Path(workflow.basedir).parent)
        write_text(output.manifest, json.dumps(
            aoc_provenance.run_manifest(params.config, SAMPLES, repo), indent=2, default=str))
        write_text(output.software, json.dumps(aoc_provenance.software_versions(executables), indent=2))
        pd.DataFrame(aoc_provenance.input_checksums(
            [*input.sheets, *input.fastas, *input.labels])
        ).to_csv(output.checksums, sep="\t", index=False)

rule AOCReport:
    input:
        tables=rules.StandardizedTables.output,
        retention=lambda wc: rules.SequenceRetention.output.csv.format(sequence=sequence_for_sample(wc.sample)),
        gard=lambda wc: rules.recombination.output.gard_json.format(sequence=sequence_for_sample(wc.sample)),
        software=rules.RunProvenance.output.software,
        structure=_structure_inputs,
    output:
        html=os.path.join(str(OUTROOT), "{sample}", "report", "index.html"),
        spec=os.path.join(str(OUTROOT), "{sample}", "report", "landscape.vl.json"),
    log:
        os.path.join(LOGDIR, "AOCReport.{sample}.log")
    run:
        aoc_report.write_sample_report(
            wildcards.sample, standard_dir(wildcards.sample), output.html, output.spec,
            retention_csv=input.retention, gard_json=input.gard, software_json=input.software,
            structure_dir=structure_dir(wildcards.sample) if input.structure else None)

rule ProjectIndex:
    input:
        reports=expand(rules.AOCReport.output.html, sample=SAMPLES),
        tables=expand(os.path.join(STANDARD_DIR, "analysis_status.csv"), sample=SAMPLES),
        provenance=rules.RunProvenance.output.manifest,
    output:
        html=os.path.join(str(OUTROOT), "index.html"),
        summary=os.path.join(str(OUTROOT), "standard", "project_summary.csv"),
        **aoc_standard.standard_table_paths(os.path.join(str(OUTROOT), "standard")),
        **(aoc_standard.parquet_output_paths(os.path.join(str(OUTROOT), "standard")) if WRITE_PARQUET else {}),
        **({"summary_parquet": os.path.join(str(OUTROOT), "standard", "project_summary.parquet")} if WRITE_PARQUET else {}),
    log:
        os.path.join(LOGDIR, "ProjectIndex.log")
    run:
        aoc_report.write_project_index(
            {s: standard_dir(s) for s in SAMPLES},
            {s: rules.AOCReport.output.html.format(sample=s) for s in SAMPLES},
            output.html, os.path.dirname(output.summary), parquet=WRITE_PARQUET)
