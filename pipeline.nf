nextflow.enable.dsl = 2

params.outdir       = 'results'
params.layer        = 'blocks.28.mlp.l3'
params.seq_file     = "${projectDir}/test/test_seq.txt"
params.ref_file     = "${projectDir}/test/ref.npz"
params.smoke_script = "${projectDir}/scripts/smoke_test.py"

params.manifest = null

process SMOKE_TEST {
    container 'alieelab/jack:evo2-embed-7b-0.0.1'
    accelerator 1
    cpus 4
    memory '24 GB'
    publishDir params.outdir, mode: 'copy'

    input:
    path script
    path seq
    path ref

    output:
    path 'smoke_out/*'

    script:
    """
    python ${script} --seq-file ${seq} --ref ${ref} --layer ${params.layer} \\
        --weights \$EVO2_WEIGHTS --checksum --out-dir smoke_out
    """
}

workflow {

    if( !params.manifest ) {
        error "Please provide a manifest CSV (set the 'manifest' parameter)"
    }

    channel
        .fromPath(params.manifest)
        .splitCsv(header: true)
        .take(2)
        // .map { row ->
        //     def vcf = "${row.file_path}"
        //     def tbi = vcf + '.tbi'
        //     tuple( row.participant_id, file(vcf, checkIfExists: true), file(tbi, checkIfExists: true) )
        // }
        .view()


    // SMOKE_TEST(file(params.smoke_script), file(params.seq_file), file(params.ref_file))
}
