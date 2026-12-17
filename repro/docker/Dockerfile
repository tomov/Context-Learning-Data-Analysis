# CON reproduction image: compiled repro (MATLAB Compiler R2024b) on the free MathWorks runtime image.
# Build context = repo root, after mccout/ was produced by pipeline/build_compiled.m (see docker/build.sh).
# MathWorks runtime image (registry containers.mathworks.com; SPEC wrote "containers/matlab-runtime", which is not on Docker Hub)
ARG BASE=containers.mathworks.com/matlab-runtime:r2024b
FROM ${BASE}
LABEL org.opencontainers.image.title="con-repro" \
      org.opencontainers.image.description="Tomov, Dorfman & Gershman (2018) J Neurosci - reproduction from OpenNeuro BIDS" \
      org.opencontainers.image.licenses="see README"
COPY mccout/repro mccout/run_repro.sh /opt/repro/
RUN chmod +x /opt/repro/repro /opt/repro/run_repro.sh && mkdir -p /data/bids /out
# BEHAV_SOURCE defaults to bids if /data/bids/sub-01 exists, else the original csv; tier B is picked up from
# /data/bids/derivatives/con-repro when the whole OpenNeuro dataset is mounted (CON_TIERB_DIR overrides)
ENV BIDS_DIR=/data/bids \
    DERIV_DIR=/out \
    NCPU=1 \
    MCR_CACHE_ROOT=/tmp/mcr_cache
WORKDIR /out
ENTRYPOINT ["/opt/repro/run_repro.sh", "/opt/matlabruntime/R2024b"]
CMD ["info"]
