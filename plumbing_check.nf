nextflow.enable.dsl = 2

params.germ_vcf    = null
params.som_vcf     = null
params.germ_pk     = null
params.som_pk      = null
params.ref_fasta   = null
params.test_script = "${projectDir}/plumbing_test.py"

process PLUMBING {
    container 'alieelab/jack:evo2-embed-env-0.0.1'     // your image A tag
    cpus 1
    memory '4 GB'

    input:
    path test_script
    path germ_vcf
    path germ_tbi
    path som_vcf
    path som_tbi
    path ref
    path ref_fai
    val germ_pk
    val som_pk

    output:
    stdout

    script:
    """
    python3 ${test_script} ${germ_vcf} ${germ_pk} ${som_vcf} ${som_pk} ${ref}
    """
}

workflow {
    if( !params.germ_vcf || !params.som_vcf || !params.germ_pk || !params.som_pk || !params.ref_fasta ) {
        error "Please set germ_vcf, som_vcf, germ_pk, som_pk and ref_fasta"
    }

    PLUMBING(
        file(params.test_script, checkIfExists: true),
        file(params.germ_vcf, checkIfExists: true),
        file(params.germ_vcf + '.tbi', checkIfExists: true),
        file(params.som_vcf, checkIfExists: true),
        file(params.som_vcf + '.tbi', checkIfExists: true),
        file(params.ref_fasta, checkIfExists: true),
        file(params.ref_fasta + '.fai', checkIfExists: true),
        params.germ_pk,
        params.som_pk
    ).view()
}