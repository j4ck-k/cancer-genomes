import argparse
import pandas as pd
import os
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


def apply_vars(som_vcf, som_pk, ref, chrom, start, end, germ_vcf = None, germ_pk=None, min_vaf=0.0, min_depth=0):

    ref_seq = list(ref.fetch(chrom, start, end).upper())

    ## Step 1: Collect all variants from somatic and germline

    variants = []
    mismatch = []

    for vcf, is_somatic, pk in [(germ_vcf, False, germ_pk), (som_vcf, True, som_pk)]:
        if vcf is None:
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


    return ''.join(ref_seq)




    # if germ_vcf:
    #         var = germ_vcf.fetch(chrom, start, end)
    
    #         offset = 0
            
    #         for v in var:
    #             pos = v.pos - start - 1 + offset
    #             alt = v.alts[0]
    #             r = v.ref
        
    #             ref_seq[pos : pos + len(r)] = list(alt)
    #             offset += len(alt) - len(r)

    # var = som_vcf.fetch(chrom, start, end)

    # offset = 0

    # for v in var:
    #     pos = v.pos - start - 1 + offset
    #     alt = v.alts[0]
    #     r = v.ref

    #     ref_seq[pos : pos + len(r)] = list(alt)
    #     offset += len(alt) - len(r)

