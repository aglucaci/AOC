###############################################################################
# Recombination: GARD breakpoints -> codon-aligned partitions (checkpoint)
###############################################################################

rule recombination:
    input:
        msa=rules.tn93_cluster.output.cluster_fasta
    output:
        gard_json=os.path.join(str(OUTROOT), "sequences", "{sequence}", "{sequence}.RD.SA.codons.cln.fa.cluster.fasta.GARD.json"),
        bestgard=os.path.join(str(OUTROOT), "sequences", "{sequence}", "{sequence}.RD.SA.codons.cln.fa.cluster.fasta.best-gard"),
    threads: GARD_PROCESSORS
    log:
        os.path.join(LOGDIR, "recombination.{sequence}.log")
    conda:
        "../../envs/rules/hyphy.yaml"
    shell:
        r"""
        {MPIRUN} -np {threads} {HYPHY_MPI} GARD --alignment {input.msa} --rv GDD --output {output.gard_json} --mode Faster ENV='TOLERATE_NUMERICAL_ERRORS=1;' \
          > {log} 2>&1
        """

checkpoint parse_gard:
    input:
        bestgard=rules.recombination.output.bestgard,
        msa=rules.remove_duplicates_msa.output.rd
    output:
        manifest=os.path.join(str(OUTROOT), "sequences", "{sequence}", "gard", "segments.json"),
        segdir=directory(os.path.join(str(OUTROOT), "sequences", "{sequence}", "gard", "segments")),
        log=os.path.join(str(OUTROOT), "sequences", "{sequence}", "{sequence}.gard.log"),
    run:
        aoc_gard.write_partitions(
            bestgard=input.bestgard,
            msa=input.msa,
            segments_dir=gard_segments_dir(wildcards.sequence),
            sequence=wildcards.sequence,
            manifest_path=output.manifest,
            log_path=output.log,
        )
