process summarize_quantitation_report {
    container params.docker_image_pyopenms
    containerOptions params.project_script_mount_options

    publishDir "${params.output_dir_base}/output/${params.quantitation_method}", mode: 'copy'

    label 'process_low'

    input:
        path(input_file)
        path(input_samples)

    output:
        path("${params.dataset_id}_${params.quantitation_method == 'DIA-NN' ? 'DIANN' : 'OpenSWATH'}_metrics.tsv"), emit: metrics

    script:
    """
    python3 ${projectDir}/src/SummarizeQuantitationReport.py \\
        --input ${input_file} \\
        --sample-csv ${input_samples} \\
        --dataset-id ${params.dataset_id} \\
        --method ${params.quantitation_method} \\
        --output ${params.dataset_id}_${params.quantitation_method == 'DIA-NN' ? 'DIANN' : 'OpenSWATH'}_metrics.tsv
    """
}
