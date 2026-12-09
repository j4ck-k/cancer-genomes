import argparse
import pandas as pd
import re
import os
import torch
from evo2 import Evo2
from tqdm.auto import tqdm

def sim_number(fname):
    m = re.search(r'sim(\d+)', fname)
    return int(m.group(1)) if m else float('inf')

def main(cancer, n_seqs, data_dir, save_dir):
    os.chdir('/mnt/scratche/slow/halab/Jack/hyena')

    evo2_model = Evo2('evo2_7b', use_kernels=True)
    layer_name = 'blocks.28.mlp.l3'

    def seq_embedding(seq: str):
        input_ids = None
        embeddings = None
        emb = None
        result = None
        try:
            input_ids = torch.tensor(
                evo2_model.tokenizer.tokenize(seq),
                dtype=torch.int,
            ).unsqueeze(0).to('cuda:0')  # SLURM + CUDA_VISIBLE_DEVICES makes this the assigned GPU

            with torch.no_grad():
                _, embeddings = evo2_model(input_ids, return_embeddings=True, layer_names=[layer_name])
                emb = embeddings[layer_name].squeeze(0)
                pooled = torch.cat([emb.mean(dim=0), emb.max(dim=0).values], dim=0)
                result = pooled.detach().cpu().float().numpy()

        except Exception as e:
            print('Failed:', e)
            result = None

        finally:
            del input_ids
            if 'embeddings' in dir():
                del embeddings
            if 'emb' in dir():
                del emb
            torch.cuda.empty_cache()

        return result

    tqdm.pandas()

    c_dir = f"data/oncogan/{data_dir}/{cancer}"

    donors = sorted([sim_number(f) for f in os.listdir(c_dir) if f.endswith('.parquet')])

    for donor in donors:

        df = pd.read_parquet(f'data/oncogan/{data_dir}/{cancer}/{cancer}_sim{donor}.parquet')
        
        print('Donor', donor)
        chroms = list(df['chrom'].unique())

        # Goal: Get embeddings per chromosome
        # Strategy: Folder per donor, file per chromosome
        # n_seqs is upper limit of sequences to sample per chromosome.

        for chrom in chroms:

            out_path = f'data/oncogan/{save_dir}/{cancer}/{cancer}_sim{donor}/chrom_{chrom}.parquet'
            if not os.path.isfile(out_path):
                print(f'Chromosome {chrom}')
                chrom_df = df[df['chrom']==chrom]
                chrom_df = chrom_df.sample(n=min(len(chrom_df), n_seqs), random_state = 42).copy()
                chrom_df['var_embedding'] = chrom_df['var_seq'].progress_apply(seq_embedding)
                os.makedirs(os.path.dirname(out_path), exist_ok=True)
                chrom_df.to_parquet(out_path)

            


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument('--cancer', type=str, required=True)
    parser.add_argument('--n_seqs', type=int, required=True)
    parser.add_argument('--data_dir', type=str, required=True)
    parser.add_argument('--save_dir', type=str, required=True)
    args = parser.parse_args()
    main(args.cancer, args.n_seqs, args.data_dir, args.save_dir)