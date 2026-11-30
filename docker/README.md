# Docker

The **current** image is built from the `Dockerfile` at the repository root (rocker/r-ver:4.4 + `install_packages.R` + `sushilib`), with the repo root as build context:

```bash
# from the repo root
docker build -t sushi .
```

`build_docker.sh` wraps the equivalent podman build (tag `sushi-podman:latest`, the tag Jenkins' `launch_job.sh` expects).

`install_packages.R` is the single source of truth for the R package set, used by both Dockerfiles.

> `docker/Dockerfile` and `docker_push_tags.sh` are legacy (pre-publication clue-mts era) and not used by the current pipeline; prefer the root `Dockerfile`.

External collaborators: see [documentation/environment_setup.md](../documentation/environment_setup.md) for how to build and use the image without PRISM infrastructure.
