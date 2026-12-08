// Assembly, polishing, circularity check and reorientation

process FLYE {
    tag "$sample"
    label 'flye'
    cpus { Math.min(params.threads as int, Runtime.runtime.availableProcessors()) }
    errorStrategy 'ignore'   // one failed assembly (e.g. too few reads) must not stop the other samples
    publishDir "${params.out_dir}/${sample}/assembly", mode: 'copy',
        saveAs: { f -> f.startsWith('versions') ? null : f }

    input:
    tuple val(sample), path(reads)

    output:
    tuple val(sample), path("${sample}.flye.fasta"), emit: assembly
    tuple val(sample), path("${sample}.flye_info.tsv"), emit: info
    path "${sample}.flye.gfa"
    path "${sample}.flye.log"
    path "versions.txt", emit: versions

    script:
    def meta  = params.flye_meta ? '--meta' : ''
    def gsize = params.flye_genome_size ? "--genome-size ${params.flye_genome_size}" : ''
    """
    flye --${params.flye_read_type} ${reads} -o flye_out -t ${task.cpus} ${meta} ${gsize} ${params.flye_extra_args}
    cp flye_out/assembly.fasta    ${sample}.flye.fasta
    cp flye_out/assembly_graph.gfa ${sample}.flye.gfa
    cp flye_out/flye.log          ${sample}.flye.log
    awk -v s=${sample} 'BEGIN{OFS="\\t"} NR==1{sub(/^#/,""); print "sample",\$0; next}{print s,\$0}' \
        flye_out/assembly_info.txt > ${sample}.flye_info.tsv
    printf 'Flye\\t%s\\n' "\$(flye --version)" > versions.txt
    """

    stub:
    """
    printf '>contig_1\\nACGTACGTACGT\\n' > ${sample}.flye.fasta
    printf 'sample\\tseq_name\\tlength\\tcov.\\tcirc.\\trepeat\\tmult.\\talt_group\\tgraph_path\\n${sample}\\tcontig_1\\t45000\\t310\\tY\\tN\\t1\\t*\\t1\\n' > ${sample}.flye_info.tsv
    touch ${sample}.flye.gfa ${sample}.flye.log
    printf 'Flye\\tstub\\n' > versions.txt
    """
}


process MAP_PAF {
    tag "$sample:round$round"
    label 'minimap2'
    cpus { Math.min(params.threads as int, Runtime.runtime.availableProcessors()) }

    input:
    tuple val(sample), path(draft, stageAs: 'draft.fasta'), path(reads)
    val round

    output:
    tuple val(sample), path(draft), path(reads), path("overlaps.paf")

    script:
    """
    minimap2 -t ${task.cpus} -x map-ont draft.fasta ${reads} > overlaps.paf
    """

    stub:
    """
    touch overlaps.paf
    """
}


process RACON {
    tag "$sample:round$round"
    label 'racon'
    cpus { Math.min(params.threads as int, Runtime.runtime.availableProcessors()) }

    input:
    tuple val(sample), path(draft, stageAs: 'draft.fasta'), path(reads), path(paf)
    val round

    output:
    tuple val(sample), path("${sample}.racon${round}.fasta"), emit: assembly
    path "versions.txt", emit: versions

    script:
    """
    # racon exits with an error when no reads overlap the draft (very low coverage);
    # keep the unpolished draft in that case instead of failing the sample
    if [ -s ${paf} ] && racon -t ${task.cpus} ${reads} ${paf} draft.fasta > racon.fasta 2> racon.log && [ -s racon.fasta ]; then
        :
    else
        echo "WARNING: racon could not polish ${sample} (no read overlaps) - keeping unpolished draft" >&2
        cp draft.fasta racon.fasta
    fi
    # keep the original contig name only (racon appends LN/RC/XC tags)
    awk '/^>/{print \$1; next}{print}' racon.fasta > ${sample}.racon${round}.fasta
    printf 'Racon\\t%s\\n' "\$(racon --version | sed 's/^v//')" > versions.txt
    """

    stub:
    """
    cp draft.fasta ${sample}.racon${round}.fasta
    printf 'Racon\\tstub\\n' > versions.txt
    """
}


// One Racon round = map reads to the current draft, then polish.
// Included under different aliases in main.nf to chain up to three rounds.
workflow RACON_ROUND {
    take:
    draft_and_reads   // tuple(sample, draft, reads)
    round

    main:
    MAP_PAF(draft_and_reads, round)
    RACON(MAP_PAF.out, round)

    emit:
    assembly = RACON.out.assembly
    versions = RACON.out.versions
}


process MEDAKA {
    tag "$sample"
    label 'medaka'
    cpus { Math.min(params.threads as int, Runtime.runtime.availableProcessors()) }
    publishDir "${params.out_dir}/${sample}/assembly", mode: 'copy', pattern: "*.medaka.fasta"

    input:
    tuple val(sample), path(draft, stageAs: 'draft.fasta'), path(reads)

    output:
    tuple val(sample), path("${sample}.medaka.fasta"), emit: assembly
    path "versions.txt", emit: versions

    script:
    def model = params.medaka_model && params.medaka_model != 'auto' ? "-m ${params.medaka_model}" : ''
    def bact  = params.medaka_bacteria ? '--bacteria' : ''
    """
    medaka_consensus -i ${reads} -d draft.fasta -o medaka_out -t ${task.cpus} ${model} ${bact}
    cp medaka_out/consensus.fasta ${sample}.medaka.fasta
    printf 'Medaka\\t%s\\n' "\$(medaka --version | awk '{print \$NF}')" > versions.txt
    """

    stub:
    """
    cp draft.fasta ${sample}.medaka.fasta
    printf 'Medaka\\tstub\\n' > versions.txt
    """
}


process CIRCULARITY {
    tag "$sample"
    label 'python'
    cpus 1
    publishDir "${params.out_dir}/${sample}/assembly", mode: 'copy'

    input:
    tuple val(sample), path(assembly), path(flye_info)

    output:
    tuple val(sample), path("${sample}.circularity.tsv")

    script:
    """
    phage_circularity.py --sample ${sample} --fasta ${assembly} --flye-info ${flye_info} \
        --out ${sample}.circularity.tsv
    """
}


process DNAAPLER {
    tag "$sample"
    label 'dnaapler'
    cpus { Math.min(params.threads as int, Runtime.runtime.availableProcessors()) }
    publishDir "${params.out_dir}/${sample}/final", mode: 'copy',
        saveAs: { f -> f.startsWith('versions') ? null : f }

    input:
    tuple val(sample), path(assembly)

    output:
    tuple val(sample), path("${sample}.final.fasta"), emit: genome
    tuple val(sample), path("${sample}.reorientation.tsv"), emit: status
    path "${sample}.dnaapler.log"
    path "versions.txt", emit: versions

    script:
    """
    n=\$(grep -c '^>' ${assembly})
    mode=phage; [ "\$n" -gt 1 ] && mode=all
    if dnaapler \$mode -i ${assembly} -o dnaapler_out -p ${sample} -t ${task.cpus} -f > ${sample}.dnaapler.log 2>&1 \
       && [ -s dnaapler_out/${sample}_reoriented.fasta ]; then
        cp dnaapler_out/${sample}_reoriented.fasta ${sample}.final.fasta
        status="reoriented (dnaapler \$mode)"
    else
        cp ${assembly} ${sample}.final.fasta
        status="not reoriented - terL not found (original orientation kept)"
    fi
    printf 'sample\\tn_contigs\\treorientation\\n%s\\t%s\\t%s\\n' "${sample}" "\$n" "\$status" > ${sample}.reorientation.tsv
    printf 'dnaapler\\t%s\\n' "\$(dnaapler --version | awk '{print \$NF}')" > versions.txt
    """

    stub:
    """
    cp ${assembly} ${sample}.final.fasta
    printf 'sample\\tn_contigs\\treorientation\\n${sample}\\t1\\treoriented (dnaapler phage)\\n' > ${sample}.reorientation.tsv
    touch ${sample}.dnaapler.log
    printf 'dnaapler\\tstub\\n' > versions.txt
    """
}
