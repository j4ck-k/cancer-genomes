#!/usr/bin/env python3

import argparse
import hashlib
import json
import random
import re
import time
from pathlib import Path

import pandas as pd
import pysam


def choose_var(record, is_somatic, sample=None, min_vaf=0.0, min_depth=0):
    """Return the single ACGTN alt allele to apply, or None to skip the record."""

    BASE_FIELD = {'A': 'AU', 'C': 'CU', 'G': 'GU', 'T': 'TU'}

    # 1. record-level filters
    keys = list(record.filter.keys())
    if keys and "PASS" not in keys:
        return None
    if record.alts is None:
        return None

    # 2. no sample column given: fall back to the first alt
    if sample is None:
        alt = record.alts[0]

    else:
        call = record.samples[sample]
        fields = set(call.keys())

        # 3a. normal tissue: use the genotype
        if not is_somatic:
            if 'GT' not in fields:
                alt = record.alts[0]
            else:
                alt_idx = next((g for g in (call['GT'] or ()) if g), None)
                if alt_idx is None:               # 0/0 or missing
                    return None
                alt = record.alts[alt_idx - 1]

        # 3b. tumour, Strelka indel record
        elif 'TIR' in fields:
            tir, tar = call['TIR'][0], call['TAR'][0]   # tier 1
            if tir + tar == 0 or tir + tar < min_depth:
                return None
            if tir / (tir + tar) < min_vaf:
                return None
            dp50, fdp50 = call.get('DP50'), call.get('FDP50')
            if dp50 and fdp50 is not None and fdp50 / dp50 > 0.1:   # noisy locus
                return None
            alt = record.alts[0]                        # Strelka indels are single-alt

        # 3c. tumour, Strelka SNV record
        elif 'AU' in fields:
            ref = record.ref.upper()
            if ref not in BASE_FIELD:                   # not a single-base REF
                return None
            counts = {b: call[f][0] for b, f in BASE_FIELD.items()}   # tier 1
            cands = [a.upper() for a in record.alts if a.upper() in counts]
            if not cands:
                return None
            alt = max(cands, key=lambda a: counts[a])
            denom = counts[alt] + counts[ref]
            if denom == 0 or denom < min_depth:
                return None
            if counts[alt] / denom < min_vaf:
                return None

        else:                                           # unknown format
            alt = record.alts[0]

    # 4. keep only plain sequence alleles (drops <DEL>, *, breakends)
    alt = alt.upper()
    if not alt or not set(alt) <= set('ACGTN'):
        return None
    return alt


def apply_vars(som_vcf, som_pk, ref, chrom, start, end, germ_vcf=None, germ_pk=None, min_vaf=0.0, min_depth=0):

    ref_str = ref.fetch(chrom, start, end).upper()
    ref_seq = list(ref_str)

    ## Step 1: Collect all variants from somatic and germline

    variants = []
    mismatch = []

    for vcf, is_somatic, pk in [(germ_vcf, False, germ_pk), (som_vcf, True, som_pk)]:
        if vcf is None:
            continue
        if chrom not in vcf.header.contigs:
            continue
        if pk is not None and pk not in vcf.header.samples:
            raise ValueError(f"{pk} not in {list(vcf.header.samples)}")

        var = vcf.fetch(chrom, start, end)
        for v in var:
            if v.start < start or v.stop > end:
                continue
            ref_window = ''.join(ref_seq[v.start - start : v.start - start + len(v.ref)])
            if v.ref.upper() != ref_window:
                mismatch.append((v.pos, v.ref, ref_window))
                continue
            alt = choose_var(v, is_somatic, sample=pk, min_vaf=min_vaf, min_depth=min_depth)
            if alt is not None:
                variants.append({'start': v.start, 'stop': v.stop, 'ref': v.ref.upper(), 'alt': alt, 'is_somatic': is_somatic})

    ## Step 2: Order Variants and Resolve Overlaps
    ## Tumor variants take priority
    variants.sort(key=lambda v: (not v['is_somatic'], v['start']))
    accepted = []

    for v in variants:
        if any(v['start'] < a['stop'] and a['start'] < v['stop'] for a in accepted):       # ignores variants that are in already edited windows
            continue
        accepted.append(v)

    accepted.sort(key=lambda v: v['start'], reverse=True)         # apply right to left so indels don't mess up indexing

    ## Step 3: Apply the Variants
    for v in accepted:
        pos = v['start'] - start
        alt = v['alt']
        r = v['ref']
        ref_seq[pos : pos + len(r)] = list(alt)

    return ''.join(ref_seq).upper(), ref_str, accepted, mismatch


def chrom_rng(seed, participant_id, chrom):
    """A random generator that depends only on seed + participant + chromosome."""
    key = f"{seed}:{participant_id}:{chrom}".encode()
    return random.Random(int(hashlib.sha256(key).hexdigest(), 16))


def particpant_df(participant_id, germline_vcf, somatic_vcf, germline_pk, somatic_pk, ref_genome_path,
                  seq_len, overlap_prop, n_windows, seed, min_vaf=0.0, min_depth=0, chroms=None, outdir=Path('.')):

    step = seq_len - int(seq_len * overlap_prop)
    if step <= 0:
        raise ValueError("overlap_prop must be below 1")

    print(f'Processing Participant {participant_id}', flush=True)
    start_time = time.perf_counter()

    with pysam.VariantFile(germline_vcf) as germ_vcf, pysam.VariantFile(somatic_vcf) as som_vcf, pysam.FastaFile(ref_genome_path) as ref_genome:
        print('Files Loaded', flush=True)

        contigs = [c for c in ref_genome.references if re.fullmatch(r"chr(\d+|X|Y)", c)]
        if chroms:
            contigs = [c for c in contigs if c in chroms]
            if not contigs:
                raise ValueError(f"None of the requested chromosomes {chroms} exist in the reference")
        rows = []

        for chrom in contigs:
            if chrom not in som_vcf.header.contigs:
                continue
            chrom_len = ref_genome.get_reference_length(chrom)

            # every window start on the grid, in a seeded random order
            starts = list(range(0, chrom_len, step))
            chrom_rng(seed, participant_id, chrom).shuffle(starts)

            kept = 0
            for start in starts:
                if kept >= n_windows:
                    break
                end = min(start + seq_len, chrom_len)

                if not any(True for _ in som_vcf.fetch(chrom, start, end)):
                    continue

                var_seq, ref_str, accepted, mismatch = apply_vars(som_vcf, somatic_pk, ref_genome, chrom,
                                                                  start, end, germ_vcf, germline_pk, min_vaf, min_depth)

                if not any(a['is_somatic'] for a in accepted):
                    continue

                rows.append({'participant_id': participant_id,
                             'chrom': chrom,
                             'start': start,
                             'end': end,
                             'var_pos': [a['start'] + 1 for a in accepted if a['is_somatic']],
                             'num_somatic': sum(a['is_somatic'] for a in accepted),
                             'num_germline': sum(not a['is_somatic'] for a in accepted),
                             'num_mismatch': len(mismatch),
                             'ref_seq': ref_str,
                             'var_seq': var_seq})
                kept += 1

            print(f'{chrom}: {kept} windows', flush=True)

    df = pd.DataFrame(rows)
    has_rows = len(rows) > 0
    elapsed = time.perf_counter() - start_time

    # one pickle per chromosome; none at all if there are no windows
    if has_rows:
        df = df.sort_values(['chrom', 'start']).reset_index(drop=True)
        df['window_index'] = df.index
        for chrom, sub in df.groupby('chrom'):
            sub.to_pickle(outdir / f'{participant_id}.chrom_{chrom}.pkl')

    info = {
        'participant_id': participant_id,
        'status': 'ok' if has_rows else 'no_windows',
        'n_windows': len(rows),
        'n_windows_per_chrom_cap': n_windows,
        'seed': seed,
        'windows_per_chrom': {k: int(v) for k, v in df['chrom'].value_counts().items()} if has_rows else {},
        'total_somatic': int(df['num_somatic'].sum()) if has_rows else 0,
        'total_germline': int(df['num_germline'].sum()) if has_rows else 0,
        'total_mismatch': int(df['num_mismatch'].sum()) if has_rows else 0,
        'seq_len': seq_len,
        'overlap_prop': overlap_prop,
        'min_vaf': min_vaf,
        'min_depth': min_depth,
        'ref_genome': ref_genome_path,
        'runtime_seconds': round(elapsed, 1),
    }

    with open(outdir / f'{participant_id}.preproc.json', 'w') as f:
        json.dump(info, f, indent=2)

    print(f'Participant {participant_id}: {len(rows)} windows, status {info["status"]}, {elapsed:.1f} s', flush=True)


def main():

    p = argparse.ArgumentParser()
    p.add_argument("--seq_len", type=int, default=10000)
    p.add_argument("--overlap_prop", type=float, default=0.1)
    p.add_argument("--min_vaf", type=float, default=0.0)
    p.add_argument("--min_depth", type=int, default=0)
    p.add_argument("--n_windows", type=int, default=250)
    p.add_argument("--seed", type=int, default=7)
    p.add_argument("--chroms", nargs="*", default=None, help="limit to these chromosomes, e.g. --chroms chr21")

    p.add_argument("--participant_id", type=str, required=True)
    p.add_argument("--germ_vcf", type=str, required=True)
    p.add_argument("--germ_platekey", type=str, required=True)
    p.add_argument("--somatic_vcf", type=str, required=True)
    p.add_argument("--somatic_platekey", type=str, required=True)
    p.add_argument("--ref_genome", type=str, required=True)

    p.add_argument("--outdir", type=str, default=".")
    args = p.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    particpant_df(participant_id=args.participant_id,
                  germline_vcf=args.germ_vcf,
                  somatic_vcf=args.somatic_vcf,
                  germline_pk=args.germ_platekey,
                  somatic_pk=args.somatic_platekey,
                  ref_genome_path=args.ref_genome,
                  seq_len=args.seq_len,
                  overlap_prop=args.overlap_prop,
                  n_windows=args.n_windows,
                  seed=args.seed,
                  min_vaf=args.min_vaf,
                  min_depth=args.min_depth,
                  chroms=args.chroms,
                  outdir=outdir)


if __name__ == "__main__":
    main()