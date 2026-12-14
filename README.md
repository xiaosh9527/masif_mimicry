<div align="center">

# MaSIF-mimicry

### Surface mimicry for protein interaction discovery

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![Python 3.9+](https://img.shields.io/badge/Python-3.9%2B-3776AB?logo=python&logoColor=white)](pyproject.toml)
[![Docker](https://img.shields.io/badge/Run_with-Docker-2496ED?logo=docker&logoColor=white)](docs/USER_GUIDE.md#portable-quick-start)
[![bioRxiv preprint](https://img.shields.io/badge/bioRxiv-preprint-b31b1b)](https://www.biorxiv.org/content/10.64898/2026.12.09.771118v1)

[Quick start](#quick-start) · [Cross-database screening](#cross-database-screening) · [Documentation](#documentation) · [Citation](#citation) · [License](#license)

</div>

---

MaSIF-mimicry identifies protein surfaces that resemble a binding interface. It
supports target-versus-database screens and screens between two prepared
databases. The repository contains the workflow used for the experiments in
[*Proteome-wide identification of the druggable CRBN interactome*](https://www.nature.com/articles/s41587-026-03237-7)
and for the cross-database host-pathogen analysis in
[*Interface mimicry enables proteome-scale interaction discovery and modeling beyond coevolution*](https://www.biorxiv.org/content/10.64898/2026.12.09.771118v1).

**Read the papers:** [Nature Biotechnology](https://www.nature.com/articles/s41587-026-03237-7) · [bioRxiv preprint](https://www.biorxiv.org/content/10.64898/2026.12.09.771118v1)

| Run | Inspect | Reproduce |
|---|---|---|
| Target-versus-database screens | Ranked mimicry hits, pose PDBs, and optional clash counts | Resolved jobs, seed lists or shards, provenance, and resumable runs |
| Cross-database screens | Query surfaces against interface databases, both chain sides | Interface-only sampling, deterministic Slurm shards, and query-list guards |
| Docker, Apptainer, or Slurm | Local or cluster execution through one launcher | Container mounts and scheduling are generated for you |

**Workflow:** target structure + prepared database → MaSIF surfaces and descriptors → mimicry alignment → ranked hits → optional co-folding

<p align="center">
  <img src="img/masif_mimicry.jpg" alt="MaSIF-mimicry overview and pipeline" width="900">
</p>

## Quick start

The everyday interface is a validated YAML job. The launcher handles container
mounts and, for cluster jobs, generates and optionally submits the Slurm script.

### 1. Set up once

Clone the upstream repository, then clone MaSIF-mimicry inside it:

```bash
git clone https://github.com/LPDI-EPFL/masif_seed.git
cd masif_seed
git clone --branch v2.2 https://github.com/xiaosh9527/masif_mimicry.git

export MASIF_SEED_ROOT="$(pwd -P)"
export MIMICRY_IMAGE="$MASIF_SEED_ROOT/masif_mimicry/masif_mimicry.sif"
export PATH="$MASIF_SEED_ROOT/masif_mimicry/bin:$PATH"
```

Follow the [portable quick start](docs/USER_GUIDE.md#portable-quick-start) to
pull or build the Linux/amd64 container image. No host Python environment is
needed for the launcher.

> **Database prerequisite:** prepared MaSIF databases are **not included** in
> the container. Use an existing lab database or follow the
> [database preparation guide](docs/USER_GUIDE.md#constructing-the-human-proteome-seed-database).
> Cross-database screening requires a second prepared query database; see
> [preparing the human PPI and pathogen databases](docs/USER_GUIDE.md#preparing-the-human-ppi-and-pathogen-databases).
> The published `v2.2` image includes cross-database mode. If you are using an
> older image, rebuild it from this checkout when using `mode: cross_database`.

### 2. Run a job

Choose a configuration, run it, and check the results:

```bash
masif-mimicry run "$MASIF_SEED_ROOT/masif_mimicry/examples/job.container.yaml"
```

Start from the [local example](examples/job.container.yaml) or the
[cluster example](examples/job.slurm-array.yaml). For Slurm jobs, set
`runtime.submit: true` when ready to submit. Omitted or false means prepare only;
`--dry-run` always prevents submission.

### 3. Check progress and results

```bash
masif-mimicry status "$MASIF_SEED_ROOT/masif_mimicry/runs/znf692-vs-mtor"
```

Outputs are written to the run directory selected by the job file. See
[results and run files](docs/USER_GUIDE.md#run-directory) for the layout. Repeat
an interrupted Slurm array job to resume it; completed shards are skipped.

## Cross-database screening

Cross-database screening applies the same surface-mimicry search between two
prepared MaSIF databases. For example, *L. pneumophila* T4SS effector domains
can be queried against human PPI interfaces. Matching fingerprints are aligned
with MaSIF, and retained poses can be refined downstream with template-guided
AlphaFold2 co-folding.

<p align="center">
  <img src="img/mimicry_cross_db.jpg" alt="Cross-database MaSIF-mimicry workflow" width="900">
</p>

*Cross-database MaSIF-mimicry workflow (Xiao et al., bioRxiv 2026).*

- `query_database` is the P2 query side, such as pathogen proteins or domains.
- `database` is the P1 interface side, such as human PPI complexes.
- `interface_only: true` restricts interface-database patches to known
  interface vertices while query surfaces remain unrestricted.
- Slurm array tasks split the interface database; every task scans the complete
  query list, and completed shards can be resumed.

Set `mode: cross_database` and disable postprocessing. Start from the
[cross-database example](examples/job.cross-database.yaml); inside the
container, `masif-mimicry init my-cross-screen --cross-database` scaffolds a
new job.

The [cross-database guide](docs/USER_GUIDE.md#cross-database-screens) documents
preparing the human PPI and pathogen databases, sampling, cutoffs, outputs, and
cluster execution. The final co-folding step is downstream; this repository
produces the MaSIF alignments and template poses.

## Documentation

| Task | Guide |
| --- | --- |
| Install, use Docker, or troubleshoot container paths | [Setup and first run](docs/USER_GUIDE.md#portable-quick-start) |
| Configure a job | [Job configuration](docs/USER_GUIDE.md#one-configuration-file) |
| Run or resume a cluster scan | [Slurm arrays](docs/USER_GUIDE.md#proteome-wide-slurm-array-scans) |
| Screen one prepared database against another | [Cross-database screens](docs/USER_GUIDE.md#cross-database-screens) |
| Prepare the human PPI and pathogen databases | [Database preparation](docs/USER_GUIDE.md#preparing-the-human-ppi-and-pathogen-databases) |
| Prepare the seed database | [Human-proteome seed database](docs/USER_GUIDE.md#constructing-the-human-proteome-seed-database) |
| Work on the code | [Development](docs/USER_GUIDE.md#development) |

## Citation

If you use MaSIF-mimicry, please cite:

- [*Proteome-wide identification of the druggable CRBN interactome*](https://www.nature.com/articles/s41587-026-03237-7).
- Xiao, S. et al. [*Interface mimicry enables proteome-scale interaction discovery and modeling beyond coevolution*](https://www.biorxiv.org/content/10.64898/2026.12.09.771118v1). *bioRxiv* (2026). DOI: [10.64898/2026.12.09.771118](https://doi.org/10.64898/2026.12.09.771118).

For cross-database screening (`mode: cross_database`), also cite the second
paper.

## License

Original MaSIF-mimicry code is released under the [MIT License](LICENSE).

MaSIF-mimicry builds on [MaSIF](https://github.com/LPDI-EPFL/masif) and
[MaSIF-seed](https://github.com/LPDI-EPFL/masif_seed), which are licensed under
the Apache License 2.0. Portions adapted from those projects remain under
Apache 2.0; see the [third-party notices](THIRD_PARTY_NOTICES.md) and the
included [Apache License 2.0](LICENSES/Apache-2.0.txt). Other third-party
dependencies retain their respective licenses.
