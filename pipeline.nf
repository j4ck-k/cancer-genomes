nextflow.enable.dsl = 2

// ---------- parameters (settings you can override on the run page) ----------
params.manifest     = null
params.ref_fasta    = null        // S3 path; its .fai must sit next to it
params.outdir       = 'results'
params.max_files    = 1           // how many manifest rows to run (-1 = all)
params.seq_len      = 10000
params.overlap_prop = 0.1
params.n_windows    = 5           // per chromosome; raise to 250 for the real run
params.min_vaf      = 0.0
params.min_depth    = 0
params.seed         = 7
params.layer        = 'blocks.28.mlp.l3'

// ---------- processes ----------
process PREPROCESS {
    tag "$pid"
    container 'alieelab/jack:evo2-embed-7b-0.0.1'
    cpus 2
    memory '8 GB'
    publishDir params.outdir, mode: 'copy', pattern: '*.preproc.json'

    input:
    tuple val(pid),
          path(germ_vcf, stageAs: 'germ/*'), path(germ_tbi, stageAs: 'germ/*'),
          path(som_vcf, stageAs: 'som/*'),   path(som_tbi, stageAs: 'som/*'),
          val(germ_key), val(som_key)
    path ref
    path ref_idx

    output:
    tuple val(pid), path("${pid}.chrom_*.pkl"), optional: true, emit: windows
    path "${pid}.preproc.json", emit: info

    script:
    """
    preprocess.py \\
        --participant_id ${pid} \\
        --germ_vcf ${germ_vcf} \\
        --germ_platekey ${germ_key} \\
        --somatic_vcf ${som_vcf} \\
        --somatic_platekey ${som_key} \\
        --ref_genome ${ref} \\
        --seq_len ${params.seq_len} \\
        --overlap_prop ${params.overlap_prop} \\
        --n_windows ${params.n_windows} \\
        --min_vaf ${params.min_vaf} \\
        --min_depth ${params.min_depth} \\
        --seed ${params.seed}
    """
}

process EVO2_EMBED {
    tag "$pid"
    container 'alieelab/jack:evo2-embed-7b-0.0.1'
    accelerator 1
    cpus 4
    memory '24 GB'
    publishDir params.outdir, mode: 'copy'

    input:
    tuple val(pid), path(windows)

    output:
    tuple val(pid), path("${pid}.window_embeddings.npz")

    script:
    """
    hostname || true
    nvidia-smi -L || true
    nvidia-smi --query-gpu=name,uuid,memory.total,driver_version --format=csv || true

    evo2_embed.py \\
        --windows ${windows} \\
        --weights \$EVO2_WEIGHTS \\
        --layer ${params.layer} \\
        --out ${pid}.window_embeddings.npz
    """
}

process AGGREGATE {
    tag "$pid"
    container 'alieelab/jack:base-env-0.0.1'
    cpus 1
    memory '4 GB'
    publishDir params.outdir, mode: 'copy'

    input:
    tuple val(pid), path(emb)

    output:
    path "${pid}.embedding.npy"

    script:
    """
    aggregate.py --embeddings ${emb} --out ${pid}.embedding.npy
    """
}

// ---------- workflow ----------
workflow {
    if( !params.manifest || !params.ref_fasta ) {
        error "Please set both the 'manifest' and 'ref_fasta' parameters"
    }

    ref     = file(params.ref_fasta, checkIfExists: true)
    ref_idx = file(params.ref_fasta + '.fai', checkIfExists: true)

    ch_files = channel
        .fromPath(params.manifest)
        .splitCsv(header: true, quote: '"')
        .filter { row ->
            def need = ['participant_id', 'germline_path', 'somatic_path', 'germline_platekey', 'somatic_platekey']
            def missing = need.findAll { !row[it] }
            if( missing )
                log.warn "Skipping participant ${row.participant_id}: missing ${missing}"
            !missing
        }
        .take(params.max_files)
        .map { row ->
            tuple(
                row.participant_id,
                file(row.germline_path, checkIfExists: true),
                file("${row.germline_path}.tbi", checkIfExists: true),
                file(row.somatic_path, checkIfExists: true),
                file("${row.somatic_path}.tbi", checkIfExists: true),
                row.germline_platekey,
                row.somatic_platekey
            )
        }

    PREPROCESS(ch_files, ref, ref_idx)
    EVO2_EMBED(PREPROCESS.out.windows)
    AGGREGATE(EVO2_EMBED.out)
}