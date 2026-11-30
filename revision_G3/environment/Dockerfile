# syntax=docker/dockerfile:1
# =============================================================================
# Dockerfile — CODEML pipeline for the G3 revision (VESPA + PAML + Python 3)
# =============================================================================
# Derived from Scripts/MKT_3_species/EnrichAlignment/filter_codon_alignment/
# divergence/Dockerfile.vespa (VESPA on Python 2.7, MIN_SEQUENCES/MIN_GENES
# lowered to 3 for 3-taxon trees), with PAML and Python 3 added so that every
# step of scripts/codeml/ runs in one container:
#
#   vespa                       VESPA 1.x on Python 2.7.18 (+ dendropy 4.4.0)
#   GenerateCodemlWorkspace.pl  VESPA Perl helper, on PATH
#   codeml                      PAML 4.10.7 (same version as the MesoCentre
#                               module `paml/4.10.7`)
#   python3                     Python 3.11 + pandas (mask_allgap_codons.py,
#                               split script, parsers)
#
# BUILD (from revision_G3/):
#   docker build -f environment/Dockerfile -t mkt_g3:1.0 environment/
#
# RUN (long-lived container, revision_G3/ mounted as /work):
#   docker run -d --name mkt_g3 -v "<revision_G3>":/work -w /work \
#       --entrypoint tail mkt_g3:1.0 -f /dev/null
#   docker exec mkt_g3 bash /work/environment/prepare_vespa_container.sh
# =============================================================================

ARG MAMBAORG_VERSION=1.5.8
FROM mambaorg/micromamba:${MAMBAORG_VERSION}

ARG VESPA_REPO=https://github.com/aewebb80/VESPA.git
ARG VESPA_REF=master
ARG PAML_VERSION=4.10.7

USER root
RUN apt-get update -qq \
    && DEBIAN_FRONTEND=noninteractive \
       apt-get install -qq --no-install-recommends git perl procps \
    && rm -rf /var/lib/apt/lists/*

# ── Python 2.7 environment for VESPA ─────────────────────────────────────────
# python2 is no longer solvable from conda-forge alone, so use defaults first.
ENV PY2_ENV=vespa_py27
RUN micromamba create -y -n "${PY2_ENV}" \
        -c defaults -c conda-forge \
        python=2.7.18 "setuptools<45" \
    && micromamba clean --all --yes
# dendropy 4.4.0 is the last release supporting Python 2.7.
RUN /opt/conda/envs/${PY2_ENV}/bin/pip install --no-cache-dir "dendropy==4.4.0"

# ── PAML + Python 3 environment ──────────────────────────────────────────────
ENV TOOLS_ENV=tools
RUN micromamba create -y -n "${TOOLS_ENV}" \
        -c conda-forge -c bioconda \
        "paml=${PAML_VERSION}" python=3.11 pandas \
    && micromamba clean --all --yes
ENV PATH=/opt/conda/envs/${TOOLS_ENV}/bin:${PATH}

# ── VESPA ────────────────────────────────────────────────────────────────────
ENV VESPA_HOME=/opt/vespa
RUN git clone --depth 1 --branch "${VESPA_REF}" "${VESPA_REPO}" "${VESPA_HOME}" \
    && git -C "${VESPA_HOME}" rev-parse HEAD > "${VESPA_HOME}/COMMIT"

# VESPA calls GenerateCodemlWorkspace.pl by name and needs -I/opt/vespa.
# MIN_SEQUENCES / MIN_GENES lowered from 7 to 3 so VESPA accepts 3-taxon
# alignments (one focal species + two outgroups).
RUN sed -i 's/use constant MIN_SEQUENCES => 7/use constant MIN_SEQUENCES => 3/' \
         /opt/vespa/CodemlWrapper/Alignment.pm \
    && sed -i 's/use constant MIN_GENES => 7/use constant MIN_GENES => 3/' \
         /opt/vespa/CodemlWrapper/Tree.pm \
    && printf '#!/bin/sh\nexec perl -I/opt/vespa /opt/vespa/GenerateCodemlWorkspace.pl "$@"\n' \
         > /usr/local/bin/GenerateCodemlWorkspace.pl \
    && chmod +x /usr/local/bin/GenerateCodemlWorkspace.pl \
    && printf '#!/bin/sh\nexec /opt/conda/envs/vespa_py27/bin/python /opt/vespa/vespa.py "$@"\n' \
         > /usr/local/bin/vespa \
    && chmod +x /usr/local/bin/vespa

WORKDIR /work
ENTRYPOINT ["/usr/local/bin/vespa"]
CMD ["--help"]
