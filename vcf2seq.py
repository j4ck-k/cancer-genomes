import argparse
import pandas as pd
import os
import pysam
import time
import re
import sys
from pathlib import Path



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


def apply_vars(som_vcf, som_pk, ref, chrom, start, end, germ_vcf = None, germ_pk=None, min_vaf=0.0, min_depth=0):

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
                variants.append({'start' : v.start, 'stop' : v.stop, 'ref' : v.ref.upper(), 'alt' : alt, 'is_somatic' : is_somatic})

    ## Step 2: Order Variants and Resolve Overlaps
    ## Tumor variants take priority
    variants.sort(key=lambda v :(not v['is_somatic'], v['start']))
    accepted = []

    for v in variants:
        if any(v['start'] < a['stop'] and a['start'] < v['stop'] for a in accepted):       # ignores variants that are in already edited windows
            continue
        accepted.append(v)

    accepted.sort(key = lambda v: v['start'], reverse=True)         # apply right to left so indels don't mess up indexing

    ## Step 3: Apply the Variants
    for v in accepted:
        pos = v['start'] - start
        alt = v['alt']
        r = v['ref']
        ref_seq[pos : pos + len(r)] = list(alt)


    return ''.join(ref_seq).upper(), ref_str, accepted, mismatch


def get_vcf(path, platekey, germline = None):

    if germline:
        full_path = os.path.join(path, f'Cancer{platekey}_Normal{germline}', 'SomaticVariations', f'{germline}_{platekey}.somatic.vcf.gz')

    else:
        full_path = os.path.join(path, platekey, 'Variations', f'{platekey}.vcf.gz')
    
    return pysam.VariantFile(full_path)


def particpant_df(row, seq_len, overlap_prop, savedir, min_vaf=0.0, min_depth=0):

    overlap = int(seq_len * overlap_prop)

    ref_genome_path = {'V4' : '/public_data_resources/reference/GRCh38/GRCh38Decoy_no_alt.fa',
                       'Dragen' : '/public_data_resources/reference/GRCh38DeAlt_HLA/GRCh38_full_analysis_set_plus_decoy_hla.fa'}

    print(f'Processing Participant {row.participant_id}')
    start_time = time.perf_counter()

    with get_vcf(row.germline_path, row.germline_platekey) as germ_vcf, get_vcf(row.somatic_path, row.somatic_platekey, row.germline_platekey) as som_vcf, pysam.FastaFile(ref_genome_path[row.delivery_version]) as ref_genome:
        print('Files Loaded')

        contigs = [c for c in ref_genome.references if re.fullmatch(r"chr(\d+|X|Y)", c)]
        rows = []

        for chrom in contigs:
            if chrom not in som_vcf.header.contigs:
                continue
            chrom_len = ref_genome.get_reference_length(chrom)
            start = 0 

            while start < chrom_len:
                end = min(start + seq_len, chrom_len)

                if any(True for _ in som_vcf.fetch(chrom, start, end)):

                    var_seq, ref_str, accepted, mismatch  = apply_vars(som_vcf, row.somatic_platekey, ref_genome, chrom, 
                                                                       start, end, germ_vcf, row.germline_platekey, min_vaf, min_depth)

                    if not any(a['is_somatic'] for a in accepted):
                        start = start + seq_len - overlap
                        continue

                    rows.append({'cancer' : row.cancer_disease_type,
                                 'subtype' : row.cancer_disease_sub_type,
                                'participant_id' : row.participant_id,
                                'chrom' : chrom,
                                'start' : start,
                                'end' : end,
                                'var_pos' : [a['start'] + 1 for a in accepted if a['is_somatic']],
                                'num_somatic' : sum(a['is_somatic'] for a in accepted),
                                'num_germline' : sum(not a['is_somatic'] for a in accepted),
                                'num_mismatch' : len(mismatch), 
                                'ref_seq' : ref_str,
                                'var_seq': var_seq})

                start = start + seq_len - overlap

    out_dir = f'{savedir}/{row.cancer_disease_type}/{row.cancer_disease_sub_type}'
    final = f'{out_dir}/participant_{row.participant_id}.pkl'
    os.makedirs(out_dir, exist_ok=True)

    pd.DataFrame(rows).to_pickle(final + '.tmp')
    os.replace(final + '.tmp', final)

    print(f'Participant {row.participant_id} saved to pickle.')
    elapsed = time.perf_counter() - start_time
    print(f'Time elapsed: {elapsed:.3f} s \n')

def main():

    p = argparse.ArgumentParser()
    p.add_argument("--seq_len", type=int, required=True)
    p.add_argument("--overlap_prop", type=float, required=True)
    p.add_argument("--min_vaf", type=float, default=0.0)
    p.add_argument("--min_depth", type=int, default=0)
    p.add_argument("--meta", required=True)
    p.add_argument("--chunk_size", type=int, required=True)
    p.add_argument("--index", type=int, default=int(os.environ.get("LSB_JOBINDEX", 1)))
    p.add_argument("--outdir", required=True)
    args = p.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    meta_df = pd.read_csv(args.meta, sep='\t')
    start = (args.index - 1) * args.chunk_size
    chunk = meta_df.iloc[start : start + args.chunk_size]
    if chunk.empty:
        print(f"Chunk {args.index} is past the end of the data.")
        return

    failed = []
    for i, row in enumerate(chunk.itertuples(index=False), 1):
        out = outdir / row.cancer_disease_type / row.cancer_disease_sub_type / f'participant_{row.participant_id}.pkl'
        if out.exists():
            print(f'Participant {row.participant_id} already completed.')
            continue
        try:
            particpant_df(row, args.seq_len, args.overlap_prop, outdir, args.min_vaf, args.min_depth)
        except Exception as e:
            print(f"Failed {row.participant_id}: {e}", file=sys.stderr)
            failed.append(row.participant_id)

        if i % 10 == 0:
            print(f"{i} / {len(chunk)} done.", flush=True)

        if failed:
            pd.DataFrame({"participant_id" : failed}).to_pickle(outdir / f"failed_{args.index:04d}.pkl")

if __name__=="__main__":
    main()

