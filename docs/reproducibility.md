# Reproducible runs, tree backends and Parquet (AOC 2.2)

AOC offers three ways to provide its software. All three use the same pinned
scientific versions: HyPhy 2.5.74, TN93 1.0.15, FastTree 2.2.0, MACSE 2.07,
and IQ-TREE 3.1.4 when selected.

| Mode | How | Exactness |
|---|---|---|
| One environment (default) | `envs/AOC.yaml`, or exactly via `envs/AOC.conda-lock.yml` | Exact builds per platform from the lockfile |
| Per-rule environments | `aoc run ... -- --sdm conda` | Exact builds from `envs/rules/<tool>.<platform>.pin.txt` |
| Container | `container:` in the config + `--sdm apptainer` | One linux-64 image, referenced by digest |

The lockfile assumes macOS 12 or newer (osx-64 and osx-arm64), because
pyarrow 26 requires it; see `envs/virtual-packages.yml`.

## Per-rule conda environments

Shell rules declare their own environment in `envs/rules/`:

| Environment | Rules |
|---|---|
| `hyphy` | CLN, strike-ambigs, GARD, FEL, MEME, aBSREL, BUSTED-S-MH |
| `macse` | `macse` |
| `fasttree` | `fasttree_partition` |
| `iqtree` | `iqtree_partition` |

```bash
aoc run --samples samples.csv --outdir results -- --sdm conda
```

- Snakemake installs each environment from the pin file for the running
  platform (linux-64, osx-64 or osx-arm64), not by re-solving.
- Without `--sdm conda`, the `conda:` directives are ignored and everything
  runs in the active AOC environment, as before.
- Rules written in Python (`run:` blocks) always run in the environment that
  runs Snakemake. That includes TN93 clustering, RELAX, Contrast-FEL and tree
  labelling, so that environment still needs HyPhy and TN93. It is the full AOC
  environment.
- The versions in each rule environment must match `envs/AOC.yaml`;
  `tests/test_v22.py` checks this.

After changing a rule environment, regenerate its pin files:

```bash
python scripts/pin_rule_envs.py
```

## Container

`Dockerfile` installs the linux-64 lockfile into a digest-pinned micromamba
base image. `.github/workflows/container.yml` publishes the image to
`ghcr.io/<owner>/aoc` on `v*` tags and prints its digest in the job summary.

Use the digest, not a tag:

```yaml
# config.yaml (or a --configfile)
container: docker://ghcr.io/<owner>/aoc@sha256:<64 hex characters>
```

```bash
aoc run --samples samples.csv --outdir results -- --sdm apptainer
```

The config schema rejects a `container` value that is not pinned by digest.
Shell rules then run inside the image; Snakemake itself, and the rules
written in Python, still run on the host.

To build the image locally:

```bash
docker build --platform linux/amd64 -t aoc:dev .
```

## Tree backend

```yaml
tree_builder: fasttree   # default: FastTree -nt -gtr (validated)
# tree_builder: iqtree   # IQ-TREE 3.1.4
iqtree_model: GTR+F+G4
iqtree_seed: 1
iqtree_threads: 1
```

- The tree file is named after its backend:
  `trees/part{part}/FastTree.treefile` or `IQTREE.treefile`, and likewise
  `selection/part{part}/<name>.labelled.treefile`.
- With a fixed seed and `iqtree_threads: 1`, IQ-TREE reruns give the same
  tree.
- **Tip check.** Both backends are checked: the tree's tip names must be
  exactly the partition alignment's sequence ids, otherwise the run stops.
  Some tree programs rewrite characters in names; HyPhy and the branch labels
  would then silently lose sequences.
- **All-gap sequences.** IQ-TREE stops with "Some sequences … are
  problematic" when a sequence is entirely gaps within a partition. This is
  common for short GARD segments of fragmentary sequences; FastTree accepts
  such sequences. AOC does not drop or graft sequences to work around it,
  so the affected sample stops before its tables and report are built (other
  samples continue with `keep-going`). Use FastTree for such data.
- **Results can differ.** HyPhy re-optimises branch lengths but keeps the
  topology, so a different tree can change selection results. AOC's
  validation and regression tests use FastTree. Treat IQ-TREE as a
  sensitivity analysis.
  - To quantify the difference, run both backends and compare them with
    `aoc compare-hyphy --a results_fasttree --b results_iqtree`.
  - As with a HyPhy upgrade, compare against a repeat FastTree run to see the
    GARD baseline noise.
  - On the bundled tiny BDNF dataset (partitions 2–4), IQ-TREE changed no
    FEL, MEME or aBSREL call. The largest site p-value difference was 0.002,
    and the BUSTED-S-MH p-value for partition 2 went from 0.22 to 0.27.

## Parquet

With `parquet: true` (the default), every standardized table is also written
as Parquet next to its CSV:

- `results/{sample}/standard/*.parquet`
- `results/standard/*.parquet`, including `project_summary.parquet`

The values are the same as in the CSV. Columns keep their types: booleans
stay booleans with nulls, and a column that mixes numbers and text is stored
as text. Each file carries `aoc_schema_version` in its metadata.

To query many runs without loading them into memory, for example with DuckDB
(not an AOC dependency):

```sql
SELECT sample_id, method, count(*) AS significant_sites
FROM 'results*/standard/site_selection.parquet'
WHERE significant
GROUP BY ALL ORDER BY significant_sites DESC;
```

Set `parquet: false` to write CSV only.
