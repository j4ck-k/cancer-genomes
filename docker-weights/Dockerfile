FROM alieelab/jack:evo2-embed-env-0.0.1

RUN HF_HUB_DISABLE_XET=1 python -c "from huggingface_hub import hf_hub_download; print(hf_hub_download(repo_id='arcinstitute/evo2_7b', filename='evo2_7b.pt', revision='bda0089f92582d5baabf0f22d9fc85f3588f6b58', local_dir='/opt/evo2'))" \
    && chmod -R a+rX /opt/evo2 \
    && ls -lh /opt/evo2 \
    && sha256sum /opt/evo2/evo2_7b.pt \
    && rm -rf /root/.cache /opt/evo2/.cache


ENV HF_HUB_OFFLINE=1
ENV EVO2_WEIGHTS=/opt/evo2/evo2_7b.pt

WORKDIR /data/
ENTRYPOINT []