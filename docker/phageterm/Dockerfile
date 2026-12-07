# PhageTermVirome 4.3 (PhageTerm) - not on Bioconda, so built here.
# Built and pushed to ghcr.io by .github/workflows/build-phageterm.yml,
# or locally with:  docker build -t ghcr.io/<you>/wf-phage-phageterm:4.3 docker/phageterm
FROM python:3.11-slim

# phagetermvirome 4.3 still depends on the deprecated 'sklearn' shim package
ENV SKLEARN_ALLOW_DEPRECATED_SKLEARN_PACKAGE_INSTALL=True \
    PIP_NO_CACHE_DIR=1 \
    MPLBACKEND=Agg

RUN apt-get update && apt-get install -y --no-install-recommends procps \
 && rm -rf /var/lib/apt/lists/* \
 && pip install phagetermvirome==4.3

# PhageTermVirome imports its own modules without a package prefix (known upstream issue)
ENV PYTHONPATH=/usr/local/lib/python3.11/site-packages/phagetermvirome

CMD ["phageterm", "--help"]
