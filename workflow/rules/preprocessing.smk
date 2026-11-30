###############################################################################
# Preprocessing: codon alignment -> cleaning -> dedup -> TN93 downsampling
###############################################################################

rule macse:
    input:
        fasta=lambda wc: codon_fasta_path(wc.sequence)
    output:
        codons=os.path.join(str(OUTROOT), "sequences", "{sequence}", "{sequence}.codons.fa"),
        aa=os.path.join(str(OUTROOT), "sequences", "{sequence}", "{sequence}.aa.fa"),
    params:
        launcher=MACSE_LAUNCHER,
        runner=MACSE_RUNNER,
        xms_mb=MACSE_XMS_MB,
        xmx_mb=MACSE_HEAP_MB,
    resources:
        mem_mb=MACSE_MEM_MB,
    log:
        os.path.join(LOGDIR, "macse.{sequence}.log")
    conda:
        "../../envs/rules/macse.yaml"
    shell:
        r"""
        mkdir -p {OUTROOT}/sequences/{wildcards.sequence}
        bash "{params.runner}" \
          --macse-bin "{params.launcher}" \
          --xms-mb {params.xms_mb} \
          --xmx-mb {params.xmx_mb} \
          -- \
          -prog alignSequences \
          -seq "{input.fasta}" \
          -out_NT "{output.codons}" \
          -out_AA "{output.aa}" \
          -max_refine_iter 3 \
          -local_realign_init 0.3 \
          -local_realign_dec 0.2 \
          > {log} 2>&1
        """

rule cln:
    input:
        codons=rules.macse.output.codons
    output:
        cln=os.path.join(str(OUTROOT), "sequences", "{sequence}", "{sequence}.codons.cln.fa")
    log:
        os.path.join(LOGDIR, "cln.{sequence}.log")
    conda:
        "../../envs/rules/hyphy.yaml"
    shell:
        r"""
        {HYPHY} CLN Universal {input.codons} 'No/No' {output.cln} > {log} 2>&1
        """

rule strike_ambigs_msa:
    input:
        cln=rules.cln.output.cln
    output:
        sa=os.path.join(str(OUTROOT), "sequences", "{sequence}", "{sequence}.SA.codons.cln.fa")
    log:
        os.path.join(LOGDIR, "strike_ambigs_msa.{sequence}.log")
    conda:
        "../../envs/rules/hyphy.yaml"
    shell:
        r"""
        {HYPHY} {STRIKE_AMBIGS_BF} --alignment {input.cln} --output {output.sa} > {log} 2>&1
        """

rule remove_duplicates_msa:
    input:
        sa=rules.strike_ambigs_msa.output.sa,
        preserve_list=_preserve_test_list_input
    output:
        rd=os.path.join(str(OUTROOT), "sequences", "{sequence}", "{sequence}.RD.SA.codons.cln.fa")
    log:
        os.path.join(LOGDIR, "remove_duplicates_msa.{sequence}.log")
    run:
        preserve_names = aoc_pre.read_preserve_names(input.preserve_list)
        preserve_arg = ""
        if PRESERVE_TEST_SEQUENCES and preserve_names:
            preserve_arg = "--preserve " + ",".join(preserve_names)
        shell(
            f"{HYPHY} {REMOVE_DUPS_BF} --msa {input.sa} {preserve_arg} "
            f"--output {output.rd} ENV='DATA_FILE_PRINT_FORMAT=9' > {log} 2>&1"
        )
        if PRESERVE_TEST_SEQUENCES and preserve_names:
            aoc_pre.restore_missing_preserved_sequences(input.sa, output.rd, preserve_names, log[0])
            aoc_pre.assert_preserved_sequences(output.rd, preserve_names)

rule tn93_cluster:
    input:
        rd=rules.remove_duplicates_msa.output.rd,
        preserve_list=_preserve_test_list_input
    output:
        cluster_json=os.path.join(str(OUTROOT), "sequences", "{sequence}", "{sequence}.RD.SA.codons.cln.fa.cluster.json"),
        cluster_fasta=os.path.join(str(OUTROOT), "sequences", "{sequence}", "{sequence}.RD.SA.codons.cln.fa.cluster.fasta"),
    params:
        threshold=lambda wc: config.get("tn93_threshold", 0.01),
        max_seqs=lambda wc: config.get("tn93_max_seqs", 20),
    log:
        os.path.join(LOGDIR, "tn93_cluster.{sequence}.log")
    run:
        preserve_names = aoc_pre.read_preserve_names(input.preserve_list)
        preserve_arg = ""
        if PRESERVE_TEST_SEQUENCES and preserve_names:
            preserve_arg = f"--preserve_list {input.preserve_list}"
        shell(
            f"python {TN93_CLUSTER_PY} "
            f"--input {input.rd} "
            f"--output_fasta {output.cluster_fasta} "
            f"--output_json {output.cluster_json} "
            f"--threshold {params.threshold} "
            f"--max_retain {params.max_seqs} "
            f"{preserve_arg} "
            f"> {log} 2>&1"
        )
        if PRESERVE_TEST_SEQUENCES and preserve_names:
            aoc_pre.assert_preserved_sequences(output.cluster_fasta, preserve_names)
