// Termini/packaging, quality assessment and annotation

process PHAGETERM {
    tag "$sample"
    label 'phageterm'
    cpus { Math.min(params.threads as int, Runtime.runtime.availableProcessors()) }
    errorStrategy 'ignore'   // PhageTerm can fail on low read-end counts; don't stop the run
    publishDir "${params.out_dir}/${sample}/phageterm", mode: 'copy',
        saveAs: { f -> f.startsWith('versions') ? null : f }

    input:
    tuple val(sample), path(genome), path(reads)

    output:
    tuple val(sample), path("${sample}.phageterm_summary.tsv"), emit: summary
    path "${sample}_PhageTerm_report.pdf", optional: true
    path "${sample}_sequence.fasta", optional: true
    path "${sample}_statistics.csv", optional: true
    path "${sample}.phageterm.log"
    path "versions.txt", emit: versions

    script:
    """
    # PhageTerm needs uncompressed reads; optionally cap the number used
    if [ "${params.phageterm_max_reads}" -gt 0 ]; then
        gzip -dc ${reads} | head -n \$(( ${params.phageterm_max_reads} * 4 )) > reads.fastq
    else
        gzip -dc ${reads} > reads.fastq
    fi
    phageterm -f reads.fastq -r ${genome} --report_title ${sample} \
        -s ${params.phageterm_seed} -d ${params.phageterm_surrounding} -c ${task.cpus} \
        > ${sample}.phageterm.log 2>&1 || echo "PhageTerm exited with an error" >> ${sample}.phageterm.log
    rm -f reads.fastq
    phageterm_summary.py --sample ${sample} --stats ${sample}_statistics.csv \
        --log ${sample}.phageterm.log --out ${sample}.phageterm_summary.tsv
    printf 'PhageTermVirome\\t%s\\n' "\$(pip show phagetermvirome 2>/dev/null | awk '/^Version/{print \$2}')" > versions.txt
    """

    stub:
    """
    printf 'sample\\tleft_terminus\\tleft_T\\tleft_padj\\tright_terminus\\tright_T\\tright_padj\\tinterpretation\\n${sample}\\t1\\t1.0\\t1e-200\\t40000\\t1.0\\t1e-200\\tfixed termini on both strands\\n' > ${sample}.phageterm_summary.tsv
    touch ${sample}.phageterm.log
    printf 'PhageTermVirome\\tstub\\n' > versions.txt
    """
}


process CHECKV {
    tag "$sample"
    label 'checkv'
    cpus { Math.min(params.threads as int, Runtime.runtime.availableProcessors()) }
    publishDir "${params.out_dir}/${sample}/checkv", mode: 'copy',
        saveAs: { f -> f.startsWith('versions') ? null : f }

    input:
    tuple val(sample), path(genome)
    path db

    output:
    tuple val(sample), path("${sample}.checkv_quality.tsv"), emit: summary
    path "checkv_out/*"
    path "versions.txt", emit: versions

    script:
    """
    checkv end_to_end ${genome} checkv_out -t ${task.cpus} -d ${db} --remove_tmp
    awk -v s=${sample} 'BEGIN{OFS="\\t"} NR==1{print "sample",\$0; next}{print s,\$0}' \
        checkv_out/quality_summary.tsv > ${sample}.checkv_quality.tsv
    printf 'CheckV\\t%s\\n' "\$(checkv -h 2>&1 | grep -oE 'v[0-9.]+' | head -1 | sed 's/^v//')" > versions.txt
    """

    stub:
    """
    mkdir -p checkv_out && touch checkv_out/quality_summary.tsv
    printf 'sample\\tcontig_id\\tcontig_length\\tprovirus\\tproviral_length\\tgene_count\\tviral_genes\\thost_genes\\tcheckv_quality\\tmiuvig_quality\\tcompleteness\\tcompleteness_method\\tcontamination\\tkmer_freq\\twarnings\\n${sample}\\tcontig_1\\t45000\\tNo\\tNA\\t70\\t40\\t0\\tComplete\\tHigh-quality\\t100.0\\tDTR (high-confidence)\\t0.0\\t1.0\\t\\n' > ${sample}.checkv_quality.tsv
    printf 'CheckV\\tstub\\n' > versions.txt
    """
}


process PHAROKKA {
    tag "$sample"
    label 'pharokka'
    cpus { Math.min(params.threads as int, Runtime.runtime.availableProcessors()) }
    publishDir "${params.out_dir}/${sample}", mode: 'copy',
        saveAs: { f -> f.startsWith('versions') ? null : f }

    input:
    tuple val(sample), path(genome)
    path db
    path custom_hmm

    output:
    tuple val(sample), path("pharokka/${sample}_length_gc_cds_density.tsv"),
                       path("pharokka/${sample}_cds_functions.tsv"),
                       path("pharokka/${sample}_map.png"), emit: tables
    path "pharokka/*"
    path "versions.txt", emit: versions

    script:
    def hmm  = custom_hmm.name != 'NO_FILE' ? "--custom_hmm ${custom_hmm}" : ''
    def meta = params.pharokka_meta ? '--meta' : ''
    def tag  = sample.replaceAll(/[^A-Za-z0-9]/, '').take(12) ?: 'PHAGE'
    """
    pharokka.py -i ${genome} -o pharokka -d ${db} -t ${task.cpus} -p ${sample} -l ${tag} \
        -g ${params.pharokka_gene_predictor} ${meta} ${hmm} -f
    # Genome maps (non-fatal if plotting fails; see pharokka/plot.log).
    # Single contig: one map. Several contigs: one map per contig in pharokka/maps/,
    # and the largest contig's map is shown in the report.
    n=\$(grep -c '^>' ${genome})
    if [ "\$n" -eq 1 ]; then
        pharokka_plotter.py -i ${genome} -n ${sample}_map -o pharokka -p ${sample} -t "${sample}" -f \
            > pharokka/plot.log 2>&1 || true
    else
        pharokka_multiplotter.py -g pharokka/${sample}.gbk -o pharokka/maps -t "${sample}" \
            > pharokka/plot.log 2>&1 || true
        largest=\$(awk '/^>/{if(id)print len"\t"id; id=substr(\$1,2); len=0; next}{len+=length(\$0)} END{print len"\t"id}' ${genome} \
                   | sort -k1,1nr | head -1 | cut -f2)
        [ -s "pharokka/maps/\${largest}.png" ] && cp "pharokka/maps/\${largest}.png" pharokka/${sample}_map.png
    fi
    [ -f pharokka/${sample}_map.png ] || touch pharokka/${sample}_map.png
    printf 'Pharokka\\t%s\\n' "\$(pharokka.py --version 2>&1 | grep -oE '[0-9]+\\.[0-9]+\\.[0-9]+' | head -1)" > versions.txt
    """

    stub:
    """
    mkdir -p pharokka
    printf 'contig\\tlength\\tgc_perc\\ttransl_table\\tcds_coding_density\\ncontig_1\\t45000\\t48.2\\t11\\t92.1\\n' > pharokka/${sample}_length_gc_cds_density.tsv
    printf 'Description\\tCount\\tcontig\\nCDS\\t70\\tcontig_1\\nhead and packaging\\t12\\tcontig_1\\ntail\\t15\\tcontig_1\\nunknown function\\t30\\tcontig_1\\nVFDB_Virulence_Factors\\t0\\tcontig_1\\nCARD_AMR_Genes\\t0\\tcontig_1\\nCRISPRs\\t0\\tcontig_1\\ntRNAs\\t1\\tcontig_1\\n' > pharokka/${sample}_cds_functions.tsv
    touch pharokka/${sample}.gbk pharokka/${sample}_map.png
    printf 'Pharokka\\tstub\\n' > versions.txt
    """
}
