FROM python:3.10-slim-bookworm

ENV DEBIAN_FRONTEND=noninteractive \
    PYTHONUNBUFFERED=1 \
    PIP_NO_CACHE_DIR=1

RUN apt-get update && apt-get install -y --no-install-recommends \
        build-essential \
        git \
        libhdf5-dev \
        libigraph-dev \
        pkg-config \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /work

RUN pip install --upgrade pip wheel setuptools && \
    pip install "numpy<2" cython && \
    pip install --no-build-isolation velocyto && \
    pip install celloracle==0.18.0 && \
    pip install jupyterlab==4.2.4 && \
    pip install "setuptools<70"

CMD ["/bin/bash"]
