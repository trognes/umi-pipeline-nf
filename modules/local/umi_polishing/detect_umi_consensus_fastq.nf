process DETECT_UMI_CONSENSUS_FASTQ {
    publishDir "${params.output}/${sample}/${target}/stats/${type}", pattern: "*.tsv", mode: 'copy', enabled: "${params.verbose}"
    publishDir "${params.output}/${sample}/${target}/${params.output_format}_umi/${type}", pattern: "*${params.output_format}", mode: 'copy', enabled: "${params.verbose}"

    input:
    tuple val(sample), val(target), path(fastq)
    val type
    path umi_extract_python

    output:
    tuple val("${sample}"), val("${target}"), path("*${params.output_format}"), emit: umi_extract_fastq
    tuple val("${sample}"), val("${target}"), path("*.tsv"), emit: umi_extract_fastq_stats

    script:
    def write_report = params.write_reports ? "--tsv" : ""
    // Consensus reads keep the constructs of the reads they were built from,
    // so they are searched the same way; their strand is taken from the
    // contexts, as the mapping's is not recorded for them.
    def use_context = params.use_context ? "--use_context --context_errors ${params.context_errors}" : ""

    """
        python ${umi_extract_python} \
        --fwd_umi ${params.fwd_umi} \
        --rev_umi ${params.rev_umi} \
        --fwd_primer ${params.fwd_context} \
        --rev_primer ${params.rev_context} \
        --max_error ${params.umi_errors} \
        --umi_ends ${params.umi_ends} \
        --adapter_length ${params.adapter_length} \
        --output_format ${params.output_format} \
        --output_filename ${fastq.baseName}_umis \
        ${use_context} \
        ${write_report} \
        -o ./ ${fastq}
    """
}
