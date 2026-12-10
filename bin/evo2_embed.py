#!/usr/bin/env python3
import argparse
import time

import numpy as np
import pandas as pd
import torch
from evo2 import Evo2


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--windows", nargs="+", required=True, help="one or more window .pkl files")
    p.add_argument("--weights", required=True, help="path to evo2_7b.pt")
    p.add_argument("--layer", default="blocks.28.mlp.l3")
    p.add_argument("--model_name", default="evo2_7b")
    p.add_argument("--out", required=True)
    args = p.parse_args()

    if not torch.cuda.is_available():
        raise RuntimeError("CUDA is not available")
    gpu = torch.cuda.get_device_name(0)
    print(f"GPU: {gpu} | torch {torch.__version__}", flush=True)

    # read all window files and put them in a fixed order
    df = pd.concat([pd.read_pickle(f) for f in args.windows], ignore_index=True)
    missing = {"chrom", "start", "end", "var_seq"} - set(df.columns)
    if missing:
        raise ValueError(f"window files are missing columns: {sorted(missing)}")
    if df.empty:
        raise ValueError("no windows to embed")
    df = df.sort_values(["chrom", "start"]).reset_index(drop=True)
    n = len(df)
    print(f"{n} windows from {len(args.windows)} file(s)", flush=True)

    model = Evo2(args.model_name, local_path=args.weights, use_kernels=True)

    def embed(seq):
        input_ids = torch.tensor(
            model.tokenizer.tokenize(seq), dtype=torch.int
        ).unsqueeze(0).to("cuda:0")
        with torch.no_grad():
            _, embeddings = model(input_ids, return_embeddings=True, layer_names=[args.layer])
            emb = embeddings[args.layer].squeeze(0)
            pooled = torch.cat([emb.mean(dim=0), emb.max(dim=0).values], dim=0)
            result = pooled.detach().cpu().float().numpy()
        del input_ids, embeddings, emb, pooled
        torch.cuda.empty_cache()
        return result

    vectors = []
    t0 = time.perf_counter()
    for i, row in enumerate(df.itertuples(index=False)):
        try:
            vectors.append(embed(row.var_seq))
        except Exception as e:
            raise RuntimeError(f"window {i} ({row.chrom}:{row.start}-{row.end}) failed: {e}") from e
        if (i + 1) % 25 == 0 or i + 1 == n:
            per = (time.perf_counter() - t0) / (i + 1)
            print(f"{i + 1}/{n} windows, {per:.2f} s per window", flush=True)

    np.savez(
        args.out,
        vectors=np.stack(vectors),
        chrom=df["chrom"].to_numpy().astype(str),
        start=df["start"].to_numpy(),
        end=df["end"].to_numpy(),
        layer=np.array(args.layer),
        model=np.array(args.model_name),
        gpu=np.array(gpu),
        torch_version=np.array(torch.__version__),
    )
    print(f"saved {args.out}", flush=True)


if __name__ == "__main__":
    main()