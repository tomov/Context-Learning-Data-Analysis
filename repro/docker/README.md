# Container

## Published image
- **Docker Hub:** [`docker.io/tomovm/con-repro`](https://hub.docker.com/r/tomovm/con-repro), tags `6f5a47c` and `latest`.
- **Digest:** `sha256:5c7cb4229bdcee118141a507ab8a96020ad7157ac95d64ee7daa61d6a051376d`.
- **Same image in the OpenNeuro dataset:** `code/containers/con-repro.tar` (docker-archive, sha256 `9f27785d10743035adfdd67941713ae9c11fa7d20b8218aaf4195517104c685a`) and `con-repro.sif` (sha256 `e65e8c59288384395208f5a029cad9bb05a3f7b95b3c27623e7c075b4af7d7e2`).

```bash
docker pull docker.io/tomovm/con-repro@sha256:5c7cb4229bdcee118141a507ab8a96020ad7157ac95d64ee7daa61d6a051376d
docker run --rm -e AGREE_TO_MATLAB_RUNTIME_LICENSE=yes -v $PWD/out:/out docker.io/tomovm/con-repro:6f5a47c all_figures
apptainer pull con-repro_6f5a47c.sif docker://docker.io/tomovm/con-repro:6f5a47c
apptainer run --env AGREE_TO_MATLAB_RUNTIME_LICENSE=yes --bind $PWD/out:/out con-repro_6f5a47c.sif check
```

`docker/Dockerfile` wraps the compiled entry point (`mccout/repro`, built by `pipeline/build_compiled.m` with
MATLAB Compiler R2024b) in the free MathWorks runtime image `containers.mathworks.com/matlab-runtime:r2024b` (override with `--build-arg BASE=...`, e.g. Docker Hub `mathworks/matlab-runtime:r2024b`). No MATLAB license
is needed to run it.

Build (repo root): `sbatch docker/build.sh` on FASSE (podman + apptainer), or
`docker build -f docker/Dockerfile -t con-repro:r2024b .` anywhere with Docker. Outputs `docker/con-repro.tar`
(docker-archive, `docker load -i`) and `docker/con-repro.sif` (Apptainer). A published copy is on Docker Hub (`docker.io/tomovm/con-repro`; tag, digest and commands on branch `repro-docker`).

The MathWorks base image requires you to accept the MATLAB Runtime license: add
`-e AGREE_TO_MATLAB_RUNTIME_LICENSE=yes` (docker) or `--env AGREE_TO_MATLAB_RUNTIME_LICENSE=yes` (apptainer) to every
run. The image does not set it for you.

Usage — every `repro` stage is a command:
```
docker run --rm -e AGREE_TO_MATLAB_RUNTIME_LICENSE=yes -v /path/to/ds_CON:/data/bids:ro -v $PWD/out:/out con-repro:r2024b preprocess 01
docker run --rm -e AGREE_TO_MATLAB_RUNTIME_LICENSE=yes -v $PWD/out:/out con-repro:r2024b all_figures      # behavioral figures need no BIDS (BEHAV_SOURCE=csv)
apptainer run -B /path/to/bids:/data/bids -B $PWD/out:/out docker/con-repro.sif glm 163 01
```
Environment: `BIDS_DIR` (/data/bids), `DERIV_DIR` (/out; figures go to /out/figures), `NCPU`, `BEHAV_SOURCE`
(`bids` | `csv` | `bids+csv`), `KEEP_INTERMEDIATE`. See the top-level README for stages.
