process ena_fastq_download {
    tag "${sra_id}"
    label 'thin_medium'
    conda "${moduleDir}/environment.yml"

    input:
    tuple val(sample_id), val(lane), val(datatype), val(library), val(sra_id)

    output:
    tuple val(sample_id), val(lane), val(datatype), val(library), path("${sra_id}_1.fastq.gz"), path("${sra_id}_2.fastq.gz"), optional: true, emit: reads
    tuple val(sample_id), val(lane), val(datatype), val(library), val(sra_id), path("ena_failed.txt"), optional: true, emit: fallback

    script:
    """
    python3 '${moduleDir}/../../bin/ena_download.py' '${sra_id}'
    """

    stub:
    """
    touch ${sra_id}_1.fastq.gz ${sra_id}_2.fastq.gz
    """
}
