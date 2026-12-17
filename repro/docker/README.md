# Container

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
