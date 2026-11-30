process PARSE_BED {
    publishDir "${params.output}/bed", mode: 'copy', enabled: "${params.verbose}"

    input:
    // staged in a subfolder: next to the per-target files written below, an
    // input named <target>.bed would be appended to while it is being read
    path bed, stageAs: 'input/*'

    output:
    path "*.bed", emit: bed_files

    script:
    """
    while read -r line; do
        # Split BED line by tab
        IFS=\$'\\t' read -r -a fields <<< "\$line"
        target=\$(echo "\${fields[3]}")

        # Write to a per-target BED file
        echo "\$line" >> \${target}.bed
    done < ${bed}
    """
}
