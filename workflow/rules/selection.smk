###############################################################################
# Phylogeny + HyPhy selection analyses, per GARD partition
###############################################################################

rule fasttree_partition:
    input:
        aln=lambda wc: _partition_fasta_by_sequence(wc.sequence, wc.part)
    output:
        tree=os.path.join(str(OUTROOT), "sequences", "{sequence}", "trees", "part{part}", "FastTree.treefile")
    log:
        os.path.join(LOGDIR, "fasttree_partition.{sequence}.part{part}.log")
    conda:
        "../../envs/rules/fasttree.yaml"
    shell:
        r"""
        mkdir -p {OUTROOT}/sequences/{wildcards.sequence}/trees/part{wildcards.part}
        {FASTTREE} -nt -gtr {input.aln} > {output.tree} 2> {log}
        """

# Optional backend (tree_builder: iqtree). Only requested when selected.
rule iqtree_partition:
    input:
        aln=lambda wc: _partition_fasta_by_sequence(wc.sequence, wc.part)
    output:
        tree=os.path.join(str(OUTROOT), "sequences", "{sequence}", "trees", "part{part}", "IQTREE.treefile")
    params:
        args=lambda wc, input, output: " ".join(aoc_phylo.iqtree_args(
            input.aln, output.tree[:-len(".treefile")], IQTREE_MODEL, IQTREE_SEED, IQTREE_THREADS))
    threads: IQTREE_THREADS
    log:
        os.path.join(LOGDIR, "iqtree_partition.{sequence}.part{part}.log")
    conda:
        "../../envs/rules/iqtree.yaml"
    shell:
        r"""
        mkdir -p {OUTROOT}/sequences/{wildcards.sequence}/trees/part{wildcards.part}
        {IQTREE} {params.args} > {log} 2>&1
        """

rule label_tree_TestForeground_partition:
    input:
        tree=lambda wc: partition_tree_file(sequence_for_sample(wc.sample), wc.part),
        aln=_partition_fasta,
        test_list=_test_list_for_sample
    output:
        tree=os.path.join(str(OUTROOT), "{sample}", "selection", "part{part}", f"{TREE_NAME}.labelled.treefile")
    log:
        os.path.join(LOGDIR, "label_tree_TestForeground_partition.{sample}.part{part}.log")
    run:
        os.makedirs(os.path.dirname(output.tree), exist_ok=True)
        aoc_phylo.check_tree_tips(input.tree, input.aln)
        logp = log_file(log)
        with open(logp, "a") as L:
            L.write("START\n")
        if not _has_test_list(input.test_list):
            shell("cp {input.tree} {output.tree}")
            with open(logp, "a") as L:
                L.write("No test list; copied tree\nEND\n")
        else:
            shell(
                f"{HYPHY} {LABEL_TREE_BF} --tree {input.tree} --list {input.test_list} "
                f"--output {output.tree} --label Test > {logp} 2>&1"
            )
            with open(logp, "a") as L:
                L.write("END\n")

rule FEL_partition:
    input:
        aln=_partition_fasta,
        tree=rules.label_tree_TestForeground_partition.output.tree
    output:
        json=os.path.join(str(OUTROOT), "{sample}", "selection", "part{part}", "FEL.json")
    params:
        branch_arg=lambda wc: _branch_arg(wc.sample)
    log:
        os.path.join(LOGDIR, "FEL_partition.{sample}.part{part}.log")
    conda:
        "../../envs/rules/hyphy.yaml"
    shell:
        r"""
        mkdir -p {OUTROOT}/{wildcards.sample}/selection/part{wildcards.part}
        {HYPHY} FEL --alignment {input.aln} --tree {input.tree} --output {output.json} --ci Yes {params.branch_arg} > {log} 2>&1
        """

rule MEME_partition:
    input:
        aln=_partition_fasta,
        tree=rules.label_tree_TestForeground_partition.output.tree
    output:
        json=os.path.join(str(OUTROOT), "{sample}", "selection", "part{part}", "MEME.json")
    params:
        branch_arg=lambda wc: _branch_arg(wc.sample)
    log:
        os.path.join(LOGDIR, "MEME_partition.{sample}.part{part}.log")
    conda:
        "../../envs/rules/hyphy.yaml"
    shell:
        r"""
        mkdir -p {OUTROOT}/{wildcards.sample}/selection/part{wildcards.part}
        {HYPHY} MEME --alignment {input.aln} --tree {input.tree} --output {output.json} {params.branch_arg} ENV='TOLERATE_NUMERICAL_ERRORS=1;' > {log} 2>&1
        """

rule ABSREL_partition:
    input:
        aln=_partition_fasta,
        tree=rules.label_tree_TestForeground_partition.output.tree
    output:
        json=os.path.join(str(OUTROOT), "{sample}", "selection", "part{part}", "ABSREL.json")
    params:
        branch_arg=lambda wc: _branch_arg(wc.sample)
    log:
        os.path.join(LOGDIR, "ABSREL_partition.{sample}.part{part}.log")
    conda:
        "../../envs/rules/hyphy.yaml"
    shell:
        r"""
        mkdir -p {OUTROOT}/{wildcards.sample}/selection/part{wildcards.part}
        {HYPHY} ABSREL --alignment {input.aln} --tree {input.tree} --output {output.json} {params.branch_arg} > {log} 2>&1
        """

rule BUSTEDS_MH_partition:
    input:
        aln=_partition_fasta,
        tree=rules.label_tree_TestForeground_partition.output.tree
    output:
        json=os.path.join(str(OUTROOT), "{sample}", "selection", "part{part}", "BUSTEDS-MH.json")
    params:
        branch_arg=lambda wc: _branch_arg(wc.sample)
    log:
        os.path.join(LOGDIR, "BUSTEDS_MH_partition.{sample}.part{part}.log")
    conda:
        "../../envs/rules/hyphy.yaml"
    shell:
        r"""
        mkdir -p {OUTROOT}/{wildcards.sample}/selection/part{wildcards.part}
        {HYPHY} BUSTED \
          --alignment {input.aln} \
          --tree {input.tree} \
          --output {output.json} \
          --srv Yes \
          --multiple-hits Double+Triple \
          {params.branch_arg} \
          > {log} 2>&1
        """


def _write_skip_or_run(input, output, log, command):
    """Run a branch-set method, or write an AOC 'skipped' JSON without a Test list."""
    os.makedirs(os.path.dirname(output.json), exist_ok=True)
    logp = log_file(log)
    with open(logp, "a") as L:
        L.write("START\n")
    if not _has_test_list(input.test_list):
        with open(output.json, "w") as fh:
            json.dump({"skipped": True, "reason": "empty_or_missing_test_list"}, fh, indent=2)
        with open(logp, "a") as L:
            L.write("Skipped (no test list)\nEND\n")
    else:
        shell(f"{command} > {logp} 2>&1")
        with open(logp, "a") as L:
            L.write("END\n")


rule RELAX_partition:
    input:
        aln=_partition_fasta,
        tree=rules.label_tree_TestForeground_partition.output.tree,
        test_list=_test_list_for_sample
    output:
        json=os.path.join(str(OUTROOT), "{sample}", "selection", "part{part}", "RELAX.json")
    log:
        os.path.join(LOGDIR, "RELAX_partition.{sample}.part{part}.log")
    run:
        _write_skip_or_run(input, output, log,
            f"{HYPHY} RELAX --alignment {input.aln} --tree {input.tree} "
            f"--output {output.json} --test Test --reference Background")

rule CFEL_partition:
    input:
        aln=_partition_fasta,
        tree=rules.label_tree_TestForeground_partition.output.tree,
        test_list=_test_list_for_sample
    output:
        json=os.path.join(str(OUTROOT), "{sample}", "selection", "part{part}", "CFEL.json")
    log:
        os.path.join(LOGDIR, "CFEL_partition.{sample}.part{part}.log")
    run:
        _write_skip_or_run(input, output, log,
            f"{HYPHY} contrast-fel --alignment {input.aln} --tree {input.tree} "
            f"--output {output.json} --branch-set Test")

###############################################################################
# Aggregate per-sample: ALL_PARTITIONS.done
###############################################################################

SELECTION_METHODS = ["FEL", "MEME", "ABSREL", "BUSTEDS-MH", "RELAX", "CFEL"]


def _all_partition_jsons_for_sample(wc):
    return [
        os.path.join(selection_part_dir(wc.sample, part), f"{method}.json")
        for part in _parts_for_sample(wc)
        for method in SELECTION_METHODS
    ]


rule run_selection_all_partitions:
    input:
        _all_partition_jsons_for_sample
    output:
        done=os.path.join(str(OUTROOT), "{sample}", "selection", "ALL_PARTITIONS.done")
    log:
        os.path.join(LOGDIR, "run_selection_all_partitions.{sample}.log")
    run:
        with open(log_file(log), "a") as L:
            L.write("START\n")
        write_text(output.done, "ok\n")
        with open(log_file(log), "a") as L:
            L.write("END\n")
