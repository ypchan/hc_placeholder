# hc_placeholder

`hc_placeholder` uses `vsearch` UC files to build a hierarchical placeholder taxonomy and writes SINTAX-compatible FASTA plus TSV tables.

The source layout is intentionally shallow:

```text
hc_placeholder/
  core.py               # FASTA, UC, clustering, taxonomy table logic
  cli.py                # command-line interface
  __main__.py           # python -m hc_placeholder entry point
pyproject.toml          # install metadata
tests/                  # lightweight standard-library tests
LOGIC_REVIEW.md         # method and table logic review
```

## Method Summary

The default workflow is:

1. Cluster all input sequences at species level (`--id 0.972`).
2. Cluster species centroids to genus (`0.901`).
3. Continue centroid-to-centroid clustering for family (`0.801`), order (`0.729`), class (`0.722`), and phylum (`0.696`).
4. Trace every original sequence through the UC files.
5. Assign placeholder names such as `hifimeta_p000001`.
6. Write all original sequences, not only centroids, to a SINTAX-compatible FASTA.

Existing `;tax=` annotations in input FASTA headers are ignored for naming. Header descriptions after the first whitespace character are not used in output IDs. Other semicolon fields in the first FASTA token, such as `;size=`, are preserved. The default domain is `Archaea`, but it can be changed with `--domain`.

## Requirements

- Python 3.9+
- `vsearch` available in `PATH`, unless using `--skip-clustering` with existing UC files

Check `vsearch`:

```bash
vsearch --version
```

## Install

Local editable install for development:

```bash
python3 -m pip install -e .
```

Local normal install:

```bash
python3 -m pip install .
```

Note: `pip` may display the distribution name as `hc-placeholder` because Python packaging normalizes underscores and hyphens in project names. The installed command is still `hc_placeholder`.

Install directly from a Git repository after publishing:

```bash
python3 -m pip install git+https://github.com/ypchan/hc_placeholder.git
```

Update from the Git repository:

```bash
python3 -m pip install -U git+https://github.com/ypchan/hc_placeholder.git
```

For isolated command-line installs, `pipx` is also suitable:

```bash
pipx install git+https://github.com/ypchan/hc_placeholder.git
pipx upgrade hc_placeholder
```

## Usage

Run clustering and build outputs:

```bash
hc_placeholder \
  --input input.fa \
  --output-prefix mydb \
  --outdir hc_cluster \
  --domain Archaea \
  --vsearch-threads 24 \
  --strand both
```

Run from the repository root without installing the console script:

```bash
python3 -m hc_placeholder --help
```

Color is enabled automatically in interactive terminals. Force or disable it with:

```bash
hc_placeholder --color always --help
hc_placeholder --color never --help
```

Import from Python:

```python
import hc_placeholder as hc

records = hc.read_fasta_records("input.fa")
```

Reuse existing UC files without rerunning `vsearch`:

```bash
hc_placeholder \
  --input input.fa \
  --output-prefix mydb \
  --outdir hc_cluster \
  --skip-clustering
```

The UC files must match the naming pattern:

```text
<prefix>.species.id0.972.uc
<prefix>.genus.id0.901.uc
<prefix>.family.id0.801.uc
<prefix>.order.id0.729.uc
<prefix>.class.id0.722.uc
<prefix>.phylum.id0.696.uc
```

`--output-prefix` is required. Use your own project or database short name, for example `mydb`; it controls output file names plus vsearch UC/centroid file names. `--placeholder-prefix` controls the names written inside the taxonomy strings and defaults to `hifimeta`.

## Outputs

For output prefix `mydb`, the main outputs are:

```text
mydb.placeholder.sintax.fa
mydb.placeholder.hierarchy.mapping.tsv
mydb.placeholder.taxonomy.tsv
mydb.placeholder.rank.summary.tsv
mydb.placeholder.name.map.tsv
```

The mapping table is the most complete audit table. It includes original IDs, centroid IDs at every rank, placeholder names, domain, and final lineage.

## Tests

The tests use only the Python standard library:

```bash
python3 -m unittest discover
```

## Notes

Placeholder ranks are operational clusters, not formally validated taxonomic names. For production reference databases, record the `vsearch` version, input FASTA checksum, threshold set, and command line for each release.
