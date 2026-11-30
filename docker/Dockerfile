FROM python:3.11-slim-bookworm

RUN apt-get update && apt-get install -y --no-install-recommends procps \
    && rm -rf /var/lib/apt/lists/*

RUN pip install --no-cache-dir torch==2.7.1

RUN pip install --no-cache-dir ninja packaging wheel setuptools
RUN pip install --no-cache-dir flash-attn==2.8.0.post2 --no-build-isolation

RUN pip install --no-cache-dir evo2==0.6.0

RUN pip install --no-cache-dir pandas==3.0.5 pysam==0.24.0

RUN pip list 2>/dev/null | grep -i -E "torch|flash|numpy|pandas|pysam|evo2|vtx|huggingface" || true
RUN python -c "import torch, flash_attn; print('torch', torch.__version__, 'cuda', torch.version.cuda); print('flash_attn', flash_attn.__version__)" || true

WORKDIR /data/
ENTRYPOINT []