process REPORT {
    label 'python'
    cpus 1
    publishDir "${params.out_dir}", mode: 'copy'

    input:
    path tables, stageAs: 'tables/*'
    path versions
    path params_json
    val sample_list

    output:
    path "wf-phage-report.html"
    path "wf-phage-summary.tsv"
    path "software_versions.txt"
    path "run_params.json"

    script:
    """
    phage_report.py --tables tables --samples '${sample_list}' --versions ${versions} \
        --params ${params_json} --wf-version '${workflow.manifest.version}' \
        --out-html wf-phage-report.html --out-tsv wf-phage-summary.tsv
    cp ${versions} software_versions.txt
    cp ${params_json} run_params.json
    """
}
