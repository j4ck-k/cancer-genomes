#!/usr/bin/env python3
import argparse

import numpy as np


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--embeddings", required=True, help=".npz from embed_evo2.py")
    p.add_argument("--out", required=True, help="output .npy")
    args = p.parse_args()

    z = np.load(args.embeddings)
    vecs = z["vectors"]                      # (n_windows, 2 * hidden): mean half, then max half

    if vecs.ndim != 2 or vecs.shape[0] == 0:
        raise ValueError(f"unexpected vectors shape {vecs.shape}")
    if vecs.shape[1] % 2:
        raise ValueError(f"vector width {vecs.shape[1]} is odd; expected mean half + max half")
    if not np.isfinite(vecs).all():
        raise ValueError("NaN or inf in window embeddings")

    h = vecs.shape[1] // 2
    participant = np.concatenate([
        vecs[:, :h].mean(axis=0),            # mean of the window means
        vecs[:, h:].max(axis=0),             # max of the window maxes
    ]).astype(np.float32)

    np.save(args.out, participant)
    print(f"{vecs.shape[0]} windows -> vector of length {participant.shape[0]}, saved {args.out}")


if __name__ == "__main__":
    main()