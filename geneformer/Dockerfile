FROM pytorch/pytorch:2.3.0-cuda12.1-cudnn8-runtime

ENV DEBIAN_FRONTEND=noninteractive \
    PYTHONUNBUFFERED=1 \
    PIP_NO_CACHE_DIR=1

WORKDIR /opt

RUN apt-get update \
 && apt-get install -y --no-install-recommends \
        git git-lfs build-essential ca-certificates \
 && git lfs install \
 && pip install --upgrade pip \
 && pip install \
        numpy==1.26.4 \
        pandas==2.2.2 \
        scipy==1.13.1 \
        scikit-learn==1.5.1 \
        matplotlib==3.9.1 \
        anndata==0.10.8 \
        scanpy==1.10.2 \
        h5py==3.11.0 \
        loompy==3.0.7 \
        transformers==4.44.2 \
        datasets==2.21.0 \
        accelerate==0.33.0 \
        peft==0.12.0 \
        tdigest==0.5.2.2 \
        pyarrow==17.0.0 \
        jupyterlab==4.2.4 \
 && git clone https://huggingface.co/ctheodoris/Geneformer /opt/Geneformer \
 && cd /opt/Geneformer \
 && pip install . \
 && rm -rf /opt/Geneformer/.git \
 && apt-get purge -y --auto-remove git git-lfs build-essential \
 && apt-get autoremove -y \
 && apt-get clean \
 && rm -rf /var/lib/apt/lists/* /root/.cache /tmp/* /var/tmp/*

WORKDIR /work
CMD ["/bin/bash"]
