process fastq_dl {
    tag "${sra_id}"
    label 'fastq_dl'
    conda "${moduleDir}/environment.yml"

    input:
    tuple val(sample_id), val(lane), val(datatype), val(library), val(sra_id)

    output:
    tuple val(sample_id), val(lane), val(datatype), val(library), path("${sra_id}_1.fastq.gz"), path("${sra_id}_2.fastq.gz"), emit: reads

    script:
    """
    source task_tmp.sh ${params.use_scratch} "\${TASK_SCRATCH_ROOT:-${params.use_scratch ? params.scratch_dir ?: '' : ''}}"
    fastq-dl -a '${sra_id}' --provider ena --only-provider --protocol https --max-attempts 4 --cpus ${task.cpus} --outdir "\$TMPDIR"

    shopt -s nullglob
    fastqs=("\$TMPDIR"/*.fastq.gz)
    if [[ \${#fastqs[@]} -ne 2 || ! -s "\$TMPDIR/${sra_id}_1.fastq.gz" || ! -s "\$TMPDIR/${sra_id}_2.fastq.gz" ]]; then
        echo "Error: fastq-dl did not produce exactly two nonempty paired FASTQs for ${sra_id}" >&2
        exit 1
    fi
    mv "\$TMPDIR/${sra_id}_1.fastq.gz" "\$TMPDIR/${sra_id}_2.fastq.gz" .
    """

    stub:
    """
    touch ${sra_id}_1.fastq.gz ${sra_id}_2.fastq.gz
    """
}
