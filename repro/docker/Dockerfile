# UEP reproduction image: compiled repro.m (MATLAB Compiler, R2024b) on the free MATLAB Runtime.
# Base: containers.mathworks.com/matlab-runtime:r2024b (falls back to docker.io/mathworks/matlab-runtime:r2024b).
# Build context is prepared by docker/build.sh (repo snapshot + compiled binary in ./bin).
# MathWorks' official MATLAB Runtime image (free to use/redistribute under the Runtime licence)
ARG BASE=containers.mathworks.com/matlab-runtime:r2024b
FROM ${BASE}

ARG MCR_ROOT=/opt/matlabruntime/R2024b
ENV MCR_ROOT=${MCR_ROOT} \
    REPO_DIR=/opt/uep-repro \
    BIDS_DIR=/data/bids \
    DERIV_DIR=/data/derivatives \
    FIG_DIR=/data/derivatives/figures \
    NCPU=1 \
    MCR_CACHE_ROOT=/tmp/mcr_cache

USER root
COPY repo/ /opt/uep-repro/
COPY bin/  /opt/uep-repro/bin/
COPY docker/entrypoint.sh /usr/local/bin/uep-repro
RUN chmod -R a+rX /opt/uep-repro && chmod a+rx /usr/local/bin/uep-repro /opt/uep-repro/bin/run_uep_repro.sh /opt/uep-repro/bin/uep_repro \
 && mkdir -p /data && chmod 1777 /data

WORKDIR /data
ENTRYPOINT ["/usr/local/bin/uep-repro"]
CMD ["info"]
