FROM nvcr.io/nvidia/pytorch:25.04-py3
RUN apt-get update && apt-get install -y --no-install-recommends procps \
    && rm -rf /var/lib/apt/lists/*

RUN echo "=== BEFORE ===" && pip list 2>/dev/null | grep -i -E "torch|flash|transformer|numpy|pandas|pysam|evo2|vtx" || true

RUN pip install --no-cache-dir evo2==0.6.0

RUN pip install --no-cache-dir pandas==3.0.5 pysam==0.24.0

RUN echo "=== AFTER ===" && pip list 2>/dev/null | grep -i -E "torch|flash|transformer|numpy|pandas|pysam|evo2|vtx" || true

WORKDIR /data/
ENTRYPOINT []