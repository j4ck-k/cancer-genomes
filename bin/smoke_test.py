#!/usr/bin/env python3
"""Smoke test for the evo2 container. Prints a clear report and writes JSON."""
import argparse, hashlib, json, os, re, subprocess, time, traceback
import numpy as np

p = argparse.ArgumentParser()
p.add_argument("--seq-file", required=True)
p.add_argument("--layer", default="blocks.28.mlp.l3")
p.add_argument("--model-name", default="evo2_7b")
p.add_argument("--weights", default=None, help="path to .pt; omit to use the HF cache")
p.add_argument("--ref", default=None, help="reference .npz to compare against")
p.add_argument("--checksum", action="store_true")
p.add_argument("--long-len", type=int, default=0, help="optional extra test at this length; 0 = skip")
p.add_argument("--ref-key", default=None, help="array name inside a reference .npz")
p.add_argument("--skip-long", action="store_true")
p.add_argument("--out-dir", default="smoke_out")
args = p.parse_args()
os.makedirs(args.out_dir, exist_ok=True)

report, state = {}, {}

def run(name, fn):
    print(f"\n=== {name} ===", flush=True)
    t0 = time.time()
    try:
        detail = fn()
        report[name] = {"status": "ok", "seconds": round(time.time() - t0, 1), "detail": detail}
        print(f"[ok] {detail}", flush=True)
    except Exception as e:
        traceback.print_exc()
        report[name] = {"status": "FAILED", "seconds": round(time.time() - t0, 1), "detail": repr(e)}
        print(f"[FAILED] {e!r}", flush=True)

def read_seq(path):  # file must contain only the sequence (no FASTA header)
    return re.sub(r"[^ACGTNacgtn]", "", open(path).read()).upper()

def embed(seq):
    import torch
    m = state["model"]
    ids = torch.tensor(m.tokenizer.tokenize(seq), dtype=torch.int).unsqueeze(0).to("cuda:0")
    with torch.inference_mode():
        _, emb = m(ids, return_embeddings=True, layer_names=[args.layer])
    return emb[args.layer]  # (1, length, hidden)

def environment():
    import torch
    if not torch.cuda.is_available():
        raise RuntimeError("CUDA not available")
    pr = torch.cuda.get_device_properties(0)
    info = {"torch": torch.__version__, "torch_cuda": torch.version.cuda, "gpu": pr.name,
            "gpu_mem_gb": round(pr.total_memory / 1e9, 1), "capability": f"{pr.major}.{pr.minor}",
            "HF_HUB_OFFLINE": os.environ.get("HF_HUB_OFFLINE")}
    try:
        print(subprocess.run(["nvidia-smi"], capture_output=True, text=True).stdout)
    except Exception as e:
        print("nvidia-smi unavailable:", e)
    return info

def flash_call():
    import torch
    from flash_attn import flash_attn_func
    q = torch.randn(1, 256, 8, 64, device="cuda", dtype=torch.bfloat16)
    out = flash_attn_func(q, q, q, causal=True)
    torch.cuda.synchronize()
    return f"output shape {tuple(out.shape)}"

def checksum():
    h = hashlib.sha256()
    with open(args.weights, "rb") as f:
        for chunk in iter(lambda: f.read(64 * 1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()

def load_model():
    import torch
    from evo2 import Evo2
    state["model"] = Evo2(args.model_name, local_path=args.weights, use_kernels=True) if args.weights else Evo2(args.model_name, use_kernels=True)
    return f"loaded; GPU memory in use {torch.cuda.memory_allocated() / 1e9:.1f} GB"

def load_ref(path, key=None):
    if path.endswith(".npz"):
        z = np.load(path)
        k = key or list(z.files)[0]
        print("reference arrays:", z.files, "| using:", k)
        return z[k]
    if path.endswith(".npy"):
        return np.load(path)
    if path.endswith((".pkl", ".pickle")):  # only unpickle files you made yourself
        import pickle
        obj = pickle.load(open(path, "rb"))
        return np.asarray(obj.to_numpy() if hasattr(obj, "to_numpy") else obj)
    raise ValueError(f"unsupported reference format: {path}")

def cosine(a, b):
    a, b = a.ravel().astype(np.float64), b.ravel().astype(np.float64)
    return float(a @ b / (np.linalg.norm(a) * np.linalg.norm(b)))

def pool(emb):  # emb: (length, hidden) -> (2*hidden,), same recipe as your pipeline
    import torch
    emb = emb.float()
    return torch.cat([emb.mean(dim=0), emb.max(dim=0).values], dim=0)

def embed_test():
    import torch
    seq = read_seq(args.seq_file)
    state["seq"] = seq
    torch.cuda.reset_peak_memory_stats()
    t0 = time.time()
    emb = embed(seq).squeeze(0)                 # (length, hidden)
    pooled = pool(emb).cpu().numpy()            # (2*hidden,)
    secs = time.time() - t0
    np.save(os.path.join(args.out_dir, "pooled_test.npy"), pooled)
    hidden = pooled.shape[0] // 2
    msg = (f"length {len(seq)}, per-position {tuple(emb.shape)}, pooled {pooled.shape}, "
           f"NaNs: {bool(np.isnan(pooled).any())}, "
           f"peak GPU memory {torch.cuda.max_memory_allocated() / 1e9:.1f} GB, {secs:.1f} s")
    if args.ref:
        ref = np.squeeze(load_ref(args.ref, args.ref_key)).astype(np.float32)
        if ref.shape == pooled.shape:
            msg += (f" | vs reference: cosine overall {cosine(pooled, ref):.6f}, "
                    f"mean-half {cosine(pooled[:hidden], ref[:hidden]):.6f}, "
                    f"max-half {cosine(pooled[hidden:], ref[hidden:]):.6f}, "
                    f"max abs diff {float(np.abs(pooled - ref).max()):.4g}")
        else:
            msg += f" | REFERENCE SHAPE MISMATCH: ref {ref.shape}, mine {pooled.shape}"
    return msg

def embed_long():
    import torch
    seq = state["seq"]
    long_seq = (seq * (args.long_len // len(seq) + 1))[: args.long_len]
    torch.cuda.reset_peak_memory_stats()
    t0 = time.time()
    x = embed(long_seq)
    torch.cuda.synchronize()
    return (f"{len(long_seq)} nt embedded, shape {tuple(x.shape)}, "
            f"peak GPU memory {torch.cuda.max_memory_allocated() / 1e9:.1f} GB, {time.time() - t0:.1f} s")

run("environment", environment)
run("flash_attn_call", flash_call)
if args.checksum and args.weights:
    run("weights_sha256", checksum)
run("load_model", load_model)
if "model" in state:
    run("embed_test_sequence", embed_test)
    if not args.skip_long and "seq" in state:
        run("embed_long_window", embed_long)

with open(os.path.join(args.out_dir, "smoke_report.json"), "w") as f:
    json.dump(report, f, indent=2)
print("\n=== SUMMARY ===")
for k, v in report.items():
    print(f"{v['status']:>6}  {k}  ({v['seconds']} s)")