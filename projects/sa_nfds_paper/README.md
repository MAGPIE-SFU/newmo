# South Africa NFDS vaccine paper

The below workflow description is WIP of the current state of this...

To start an interactive R session for the project run :

```bash
docker compose run --rm sa_nfds_paper R
```


## Create the results

With Docker (recommended):

```bash
docker compose build sa_nfds_paper
docker compose run --rm sa_nfds_paper
```

Without Docker, from the repo root in R:

```r
Sys.setenv(TAR_PROJECT = "sa_nfds_paper")
targets::tar_make()
```

### Debug run of whole pipeline

To run the pipeline with debug settings run:

```bash
docker compose run --rm sa_nfds_paper_debug
```

This uses debug settings defined at the bottom of the [config.R](config.R#207) file, should finish in about three minutes.

### Create only missing results

With the following command you can create only missing outputs from the workflow, it will use cached information that might be out of date so use with care!

```bash
docker compose run --rm sa_nfds_paper Rscript projects/sa_nfds_paper/scratch/make_missing_targets_only.R
```

## Outputs

- `results/paper_plots/`: Contains all plots that are in the main paper
- `results/paper_plots/supplement/`: Contains all plots that are in the supplement
- `results/plots/`: misc figures that are mostly for diagnostics
- `results/computed_data/`: tables and data behind the figures

## Workflow

See the [pipeline diagram](pipeline.md) for how the targets fit together.

After adding or removing targets, regenerate it with
`Rscript projects/sa_nfds_paper/update_pipeline_diagram.R`.


## Running on the cluster (Apptainer)

Apptainer doesn't run on macOS, so the Docker image is exported as a tarball and the Apptainer image (`.sif`) is built on the cluster.

### Build and export the Docker image (Mac)

Build the docker container for the cluster's architecture:

```bash
docker buildx build --platform linux/amd64 -t sa_nfds_paper:latest --load .
docker save sa_nfds_paper:latest | gzip > sa_nfds_paper.tar.gz
```

Transfer `sa_nfds_paper.tar.gz` to the cluster (e.g. via Globus).

### Build the Apptainer image (cluster)

To build the apptainer `sif` file you can do so while in an interactive session:

```bash
salloc --time=1:00:00 --mem=8G --cpus-per-task=2
module load apptainer
export APPTAINER_CACHEDIR=$SLURM_TMPDIR/cache
export APPTAINER_TMPDIR=$SLURM_TMPDIR/tmp
mkdir -p $APPTAINER_CACHEDIR $APPTAINER_TMPDIR
gunzip -c sa_nfds_paper.tar.gz > $SLURM_TMPDIR/img.tar
apptainer build --force sa_nfds_paper.sif docker-archive://$SLURM_TMPDIR/img.tar
```
Type `exit` when done to release the compute node and end the interactive session.

### Submit the workflow

From the root directory i.e. `../../` submit the `run_fir.slurm` file:

```bash
sbatch projects/sa_nfds_paper/run_fir.slurm
```
