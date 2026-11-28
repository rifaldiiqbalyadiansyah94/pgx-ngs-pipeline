process RUN_PHARMCAT {
    tag "$sample_id"
    publishDir "${params.outdir}/pharmcat", mode: 'copy'
    container "pgkb/pharmcat:${params.pharmcat_version}"

    input:
    tuple val(sample_id), path(vcf), path(tbi), path(outside_call, stageAs: 'outside_input.tsv')

    output:
    tuple val(sample_id), path("${sample_id}.report.html"),    emit: html
    tuple val(sample_id), path("${sample_id}.report.json"),    emit: json
    tuple val(sample_id), path("${sample_id}.match.json"),     emit: match
    tuple val(sample_id), path("${sample_id}.phenotype.json"), emit: phenotype

    script:
    // Optional outside call (e.g. CYP2D6, HLA). PharmCAT reads "<-bf name>.outside.tsv"
    // from the output directory (-o .), so the file is copied there under that name.
    def stage_outside = outside_call ? "cp outside_input.tsv ${sample_id}.outside.tsv" : ''
    """
    ${stage_outside}
    pharmcat_pipeline ${vcf} \\
        -o . \\
        -bf ${sample_id} \\
        -reporterJson \\
        -reporterHtml
    """
}
