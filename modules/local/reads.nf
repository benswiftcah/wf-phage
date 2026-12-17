// Read handling: concatenation, host removal, QC, filtering, subsampling

process CONCAT_READS {
    tag "$sample"
    label 'seqkit'
    cpus 1

    input:
    tuple val(sample), path(fastqs, stageAs: 'in/*')

    output:
    tuple val(sample), path("${sample}.fastq.gz"), emit: reads
    path "versions.txt", emit: versions

    script:
    """
    # Concatenate every chunk (gzipped or not) into one gzipped FASTQ per sample
    for f in in/*; do
        case "\$f" in
            *.gz) cat "\$f" ;;
            *)    gzip -c "\$f" ;;
        esac
    done > ${sample}.fastq.gz
    printf 'seqkit\\t%s\\n' "\$(seqkit version | sed 's/seqkit v//')" > versions.txt
    """

    stub:
    """
    cat in/* > ${sample}.fastq.gz
    printf 'seqkit\\tstub\\n' > versions.txt
    """
}


process HOST_REMOVAL {
    tag "$sample"
    label 'minimap2'
    cpus { Math.min(params.threads as int, Runtime.runtime.availableProcessors()) }
    publishDir "${params.out_dir}/${sample}/reads", mode: 'copy', pattern: '*.host_removal.txt'

    input:
    tuple val(sample), path(reads)
    path host

    output:
    tuple val(sample), path("${sample}.dehost.fastq.gz"), emit: reads
    path "${sample}.host_removal.txt", emit: stats

    script:
    """
    minimap2 -t ${task.cpus} -ax map-ont ${host} ${reads} \
        | samtools view -b -o mapped.bam -
    samtools flagstat mapped.bam > ${sample}.host_removal.txt
    samtools fastq -f 4 mapped.bam | gzip -c > ${sample}.dehost.fastq.gz
    rm mapped.bam
    """

    stub:
    """
    cp ${reads} ${sample}.dehost.fastq.gz
    echo stub > ${sample}.host_removal.txt
    """
}


process READ_STATS {
    tag "$sample:$stage"
    label 'seqkit'
    cpus 2

    input:
    tuple val(sample), path(reads), val(stage)

    output:
    path "${sample}.${stage}.readstats.tsv"

    script:
    """
    seqkit stats -a -T -j ${task.cpus} ${reads} \
        | awk -v s=${sample} -v st=${stage} 'BEGIN{OFS="\\t"} NR==1{print "sample","stage",\$0; next}{print s,st,\$0}' \
        > ${sample}.${stage}.readstats.tsv
    """

    stub:
    """
    printf 'sample\\tstage\\tfile\\tformat\\ttype\\tnum_seqs\\tsum_len\\tmin_len\\tavg_len\\tmax_len\\tQ1\\tQ2\\tQ3\\tsum_gap\\tN50\\tN50_num\\tQ20(%%)\\tQ30(%%)\\tAvgQual\\tGC(%%)\\tsum_n\\n' > ${sample}.${stage}.readstats.tsv
    printf '${sample}\\t${stage}\\t${reads}\\tFASTQ\\tDNA\\t12000\\t60000000\\t200\\t5000\\t48000\\t1500\\t3500\\t7000\\t0\\t8000\\t2500\\t90.1\\t80.2\\t18.5\\t45.0\\t0\\n' >> ${sample}.${stage}.readstats.tsv
    """
}


process NANOPLOT {
    tag "$sample"
    label 'nanoplot'
    cpus 2
    publishDir "${params.out_dir}/${sample}/nanoplot", mode: 'copy', saveAs: { f -> f == "versions.txt" ? null : f }

    input:
    tuple val(sample), path(reads)

    output:
    path "*", emit: plots
    path "versions.txt", emit: versions

    script:
    """
    NanoPlot --fastq ${reads} -t ${task.cpus} -o . -p ${sample}_ --N50 --tsv_stats --no_static 2> /dev/null \
      || NanoPlot --fastq ${reads} -t ${task.cpus} -o . -p ${sample}_ --N50 --tsv_stats
    printf 'NanoPlot\\t%s\\n' "\$(NanoPlot --version | awk '{print \$NF}')" > versions.txt
    """

    stub:
    """
    touch ${sample}_NanoPlot-report.html
    printf 'NanoPlot\\tstub\\n' > versions.txt
    """
}


process FILTER_READS {
    tag "$sample"
    label 'chopper'
    cpus { Math.min(params.threads as int, Runtime.runtime.availableProcessors()) }
    publishDir "${params.out_dir}/${sample}/reads", mode: 'copy', enabled: params.keep_filtered_reads

    input:
    tuple val(sample), path(reads)

    output:
    tuple val(sample), path("${sample}.filtered.fastq.gz"), emit: reads
    path "versions.txt", emit: versions

    script:
    def maxlen = params.max_read_length ? "--maxlength ${params.max_read_length}" : ''
    def head   = params.headcrop ? "--headcrop ${params.headcrop}" : ''
    def tail   = params.tailcrop ? "--tailcrop ${params.tailcrop}" : ''
    """
    pigz -dc -p ${task.cpus} ${reads} \
      | chopper -q ${params.min_read_qual} -l ${params.min_read_length} ${maxlen} ${head} ${tail} -t ${task.cpus} \
      | pigz -p ${task.cpus} > ${sample}.filtered.fastq.gz
    printf 'chopper\\t%s\\n' "\$(chopper --version | awk '{print \$NF}')" > versions.txt
    """

    stub:
    """
    cp ${reads} ${sample}.filtered.fastq.gz
    printf 'chopper\\tstub\\n' > versions.txt
    """
}


process SUBSAMPLE_READS {
    tag "$sample"
    label 'filtlong'
    cpus 1

    input:
    tuple val(sample), path(reads), val(genome_size)

    output:
    tuple val(sample), path("${sample}.subsampled.fastq.gz"), emit: reads
    path "versions.txt", emit: versions

    script:
    // Keep the best reads up to expected genome size x assembly_coverage bases.
    // Subsampling exists only to stop runaway coverage fragmenting the assembly,
    // so it must never cut below min_assembly_bases: a probe that underestimates
    // the genome would otherwise starve the real assembly of reads. A size of 0
    // means the size is unknown, so keep everything.
    def size = genome_size as long
    def floor = params.min_assembly_bases as long
    def want = Math.max(size * (params.assembly_coverage as long), floor)
    def target = size > 0 ? "--target_bases ${want}" : ''
    """
    filtlong ${target} --min_length ${params.min_read_length} ${reads} \
        | gzip -c > ${sample}.subsampled.fastq.gz
    printf 'Filtlong\\t%s\\n' "\$(filtlong --version | awk '{print \$NF}')" > versions.txt
    """

    stub:
    """
    cp ${reads} ${sample}.subsampled.fastq.gz
    printf 'Filtlong\\tstub\\n' > versions.txt
    """
}
