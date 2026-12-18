// Representative genome selection, collection into one FASTA, and
// all-vs-all intergenomic similarity across the samples in a run.

process REPRESENTATIVE {
    tag "$sample"
    label 'seqkit'
    cpus 1

    input:
    tuple val(sample), path(genome)

    output:
    tuple val(sample), path("${sample}.genome.fasta"), emit: genome
    path "${sample}.representative.tsv", emit: table

    script:
    """
    # The longest contig is the genome; the rest of the final FASTA is
    # co-purifying fragments, host remnants and small elements.
    seqkit sort --by-length --reverse ${genome} | seqkit head -n 1 > rep.fa

    if [ ! -s rep.fa ]; then
        : > ${sample}.genome.fasta
        printf '%s\\tnone\\t0\\n' "${sample}" > ${sample}.representative.tsv
        exit 0
    fi

    name=\$(grep '^>' rep.fa | head -n1 | sed 's/^>//' | awk '{print \$1}')
    len=\$(seqkit fx2tab --length --only-id --name rep.fa | awk 'NR==1{print \$2}')

    printf '>%s %s length=%s\\n' "${sample}" "\$name" "\$len" > ${sample}.genome.fasta
    seqkit seq --seq --line-width 70 rep.fa >> ${sample}.genome.fasta

    printf '%s\\t%s\\t%s\\n' "${sample}" "\$name" "\$len" > ${sample}.representative.tsv
    """

    stub:
    """
    printf '>%s stub length=100\\n' "${sample}" > ${sample}.genome.fasta
    printf 'ACGT\\n' >> ${sample}.genome.fasta
    printf '%s\\tstub\\t100\\n' "${sample}" > ${sample}.representative.tsv
    """
}

process COLLECT_GENOMES {
    label 'seqkit'
    cpus 1
    publishDir "${params.out_dir}/genomes", mode: 'copy'

    input:
    path genomes
    path tables

    output:
    path "all_genomes.fasta", emit: fasta
    path "all_genomes.tsv"

    script:
    """
    printf 'sample\\tcontig\\tlength\\n' > all_genomes.tsv
    cat ${tables} | sort >> all_genomes.tsv

    # skip samples whose representative came out empty
    : > all_genomes.fasta
    for f in ${genomes}; do
        if [ -s "\$f" ]; then cat "\$f" >> all_genomes.fasta; fi
    done
    """

    stub:
    """
    printf 'sample\\tcontig\\tlength\\n' > all_genomes.tsv
    cat ${tables} >> all_genomes.tsv
    cat ${genomes} > all_genomes.fasta
    """
}

process SIMILARITY_BLAST {
    label 'blast'
    cpus { Math.min(params.threads as int, Runtime.runtime.availableProcessors()) }

    input:
    path fasta

    output:
    path "blast.tsv", emit: hits
    path "versions.txt", emit: versions

    script:
    """
    n=\$(grep -c '^>' ${fasta} || true)
    if [ "\$n" -lt 2 ]; then
        : > blast.tsv
        printf 'BLAST\\tnot run\\n' > versions.txt
        exit 0
    fi

    makeblastdb -in ${fasta} -dbtype nucl -out db > /dev/null

    # -max_target_seqs must exceed the sample count, or pairs drop silently
    blastn -query ${fasta} -db db \\
        -outfmt '6 qseqid sseqid pident length nident qstart qend sstart send evalue bitscore' \\
        -evalue 1e-5 -word_size 11 -num_threads ${task.cpus} \\
        -max_target_seqs 10000 > blast.tsv

    printf 'BLAST\\t%s\\n' "\$(blastn -version | head -n1 | awk '{print \$2}')" > versions.txt
    """

    stub:
    """
    : > blast.tsv
    printf 'BLAST\\tstub\\n' > versions.txt
    """
}

process SIMILARITY_STATS {
    label 'python'
    cpus 1
    publishDir "${params.out_dir}/similarity", mode: 'copy'

    input:
    path fasta
    path hits

    output:
    path "intergenomic_similarity.tsv", emit: matrix
    path "genome_clusters.tsv",         emit: clusters
    path "similarity_pairs.tsv"

    script:
    """
    if [ ! -s ${hits} ]; then
        echo "fewer than two genomes - nothing to compare" > similarity_pairs.tsv
        cp similarity_pairs.tsv intergenomic_similarity.tsv
        cp similarity_pairs.tsv genome_clusters.tsv
        exit 0
    fi

    genome_similarity.py --fasta ${fasta} --blast ${hits} \\
        --matrix intergenomic_similarity.tsv \\
        --pairs similarity_pairs.tsv \\
        --clusters genome_clusters.tsv \\
        --species-threshold ${params.species_threshold} \\
        --genus-threshold ${params.genus_threshold}
    """

    stub:
    """
    printf 'stub\\n' > intergenomic_similarity.tsv
    printf 'stub\\n' > genome_clusters.tsv
    printf 'stub\\n' > similarity_pairs.tsv
    """
}
