#!/usr/bin/env python3
import re
import sys
import pysam

germ_path, germ_pk, som_path, som_pk, ref_path = sys.argv[1:6]

ref = pysam.FastaFile(ref_path)
vcfs = [("germline", pysam.VariantFile(germ_path), germ_pk),
        ("somatic",  pysam.VariantFile(som_path),  som_pk)]

pat = re.compile(r"chr(\d+|X|Y)")
ref_chroms = [c for c in ref.references if pat.fullmatch(c)]
print("reference: first contigs", list(ref.references[:5]), "| chr1-22,X,Y found:", len(ref_chroms))
if ref_chroms:
    print("reference fetch, bases returned from", ref_chroms[0], ":", len(ref.fetch(ref_chroms[0], 0, 100)))

for name, vcf, pk in vcfs:
    print(f"\n=== {name} ===")

    # check 2: is the platekey a sample in this VCF?
    samples = list(vcf.header.samples)
    print("samples in header:", samples, "| platekey present:", pk in samples)

    # check 3: do contig names match the reference's style?
    contigs = list(vcf.header.contigs.keys())
    shared = [c for c in ref_chroms if c in vcf.header.contigs]
    print("first contigs:", contigs[:5], "| shared with reference:", len(shared), "of", len(ref_chroms))

    # check 4: can we fetch records, and do their REF alleles match the reference?
    chrom = next((c for c in shared if next(vcf.fetch(c), None) is not None), None)
    if chrom is None:
        print("no records found on any shared chromosome")
        continue
    print("first chromosome with records:", chrom)
    first = next(vcf.fetch(chrom))
    print("first record:", first.pos, first.ref, first.alts)

    checked = mismatches = 0
    for rec in vcf.fetch(chrom):
        ref_bases = ref.fetch(chrom, rec.start, rec.start + len(rec.ref)).upper()
        mismatches += rec.ref.upper() != ref_bases
        checked += 1
        if checked == 200:
            break
    print(f"ref mismatches: {mismatches} of {checked} records checked")