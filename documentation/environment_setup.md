# Environment setup

Sushi's modules are R scripts launched by small shell wrappers. The supported way to run them outside PRISM's infrastructure is **Docker**, using the image built from this repository — it pins R 4.4 and every required package, so nothing on your machine matters except Docker itself.

> **macOS users: Docker is required**, not just recommended. The `collate_counts` module shells out to GNU `zcat`/`wc`, and the BSD versions that ship with macOS behave differently, causing hard-to-diagnose failures. Running natively works on Linux only.

## Option A: Docker (recommended)

Requirements: [Docker](https://docs.docker.com/get-docker/) (or Podman) and ~10 GB of disk for the image build.

```bash
git clone https://github.com/theprismlab/sushi.git
cd sushi
docker build -t sushi .
```

The build takes a while (it compiles a full tidyverse/Bioconductor stack). When it finishes, verify:

```bash
docker run --rm sushi Rscript -e 'library(tidyverse); library(rhdf5); sessionInfo()'
```

Two details of how the image is used (the commands in [running_sushi.md](running_sushi.md) already handle both):

1. **Mount the repository and run from `scripts/`.** The scripts reference each other by relative path and locate the column schema relative to the repository root, so containers are started with `-v "$PWD":/workspace -w /workspace/scripts`. The copy of the scripts baked into the image at `/scripts` is not usable on its own.
2. **Mount your build directory at the same absolute path you set in `BUILD_DIR`.** The pipeline writes absolute paths into its own outputs, so the path must look identical inside and outside the container: `-v /data/my_build:/data/my_build`.

## Option B: native R (Linux only)

If you cannot use Docker, replicate what the [Dockerfile](../Dockerfile) does:

1. Install **R 4.4**.
2. Install the system libraries R packages compile against (Debian/Ubuntu names):

   ```bash
   sudo apt-get install -y libssl-dev libxml2-dev libcairo2-dev libsqlite3-dev \
     libmariadb-dev-compat libpq-dev libssh2-1-dev libhdf5-dev \
     libcurl4-openssl-dev libbz2-dev liblzma-dev jq
   ```

3. Install the R packages:

   ```bash
   Rscript docker/install_packages.R
   ```

   This installs more than the external workflow strictly needs (e.g. `aws.s3` and `taigr` are only used internally), but using the one canonical script keeps your environment identical to ours.

4. Run modules from the `scripts/` directory of a full repository checkout:

   ```bash
   cd sushi/scripts
   set -a; source ../my_build.env; set +a
   bash collate_counts/collate_counts.sh
   ```

   (`set -a` exports every variable in the env file, which is what the Docker `--env-file` flag does for Option A.)

The full checkout matters: the scripts find the column schema (`sushilib/sushi_io/schema.yml`) by walking up to the repository root, so running from a partial copy of `scripts/` fails with `Schema file not found`.

## Checking your versions

Each pipeline run is reproducible to a git commit: record `git rev-parse HEAD` of the checkout you ran with your results. The R package versions used in PRISM production are the ones the Dockerfile resolves at build time; the vignette's "R environment information" section shows a known-good set.
