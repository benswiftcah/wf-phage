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
    cp flye_out/assembly_graph.gfa ${sample}.flye.gfa
    cp flye_out/flye.log          ${sample}.flye.log

    # Pad contig numbers to a fixed width (contig_1 -> contig_0001). Pharokka 1.9.1
    # builds protein ids by gluing the contig name straight onto the gene number, so
    # contig_1 + gene 48 and contig_14 + gene 8 both come out as "contig_148" and it
    # dies on the duplicate. Equal-length names make that collision impossible.
    # Done to the assembly and the info table together so they stay matched.
    width=\$(awk '/^>/ { n = \$1; sub(/^>[A-Za-z]*_?/, "", n); if (n ~ /^[0-9]+\$/ && length(n) > w) w = length(n) } END { print (w > 4 ? w : 4) }' flye_out/assembly.fasta)
    awk -v w="\$width" '
        substr(\$0,1,1) == ">" {
            name = substr(\$1, 2)
            if (name ~ /^[A-Za-z]+_[0-9]+\$/) {
                num = name; sub(/^[A-Za-z]+_/, "", num)
                pre = name; sub(/[0-9]+\$/, "", pre)
                printf(">%s%0" w "d\\n", pre, num); next
            }
            print; next
        }
        { print }' flye_out/assembly.fasta > ${sample}.flye.fasta

    awk -v s=${sample} -v w="\$width" 'BEGIN{OFS="\\t"}
        NR==1 { sub(/^#/,""); print "sample", \$0; next }
        {
            if (\$1 ~ /^[A-Za-z]+_[0-9]+\$/) {
                num = \$1; sub(/^[A-Za-z]+_/, "", num)
                pre = \$1; sub(/[0-9]+\$/, "", pre)
                \$1 = sprintf("%s%0" w "d", pre, num)
            }
            print s, \$0
        }' flye_out/assembly_info.txt > ${sample}.flye_info.tsv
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


// Measures the genome from the reads themselves: a quick, cheap Flye assembly
// of a small slice of the data, just to learn how big the thing is. The real
// assembly then gets the right depth of coverage. Never fails a sample: if it
// cannot tell, it reports 0 and the full read set is used.
process ESTIMATE_GENOME_SIZE {
    tag "$sample"
    label 'flye'
    cpus { Math.min(params.threads as int, Runtime.runtime.availableProcessors()) }
    publishDir "${params.out_dir}/${sample}/assembly", mode: 'copy',
        saveAs: { f -> f == 'probe.fastq' ? null : f }

    input:
    tuple val(sample), path(reads)

    output:
    tuple val(sample), path("${sample}.genome_size.tsv"), emit: estimate
    path "${sample}.size_probe.log"

    script:
    def probe = params.size_probe_bases as long
    """
    set +e
    # Take a slice of the reads, long ones first, using only gzip and awk: this
    # runs in the Flye container, which has no read-filtering tools in it.
    gzip -dc ${reads} | awk -v max=${probe} -v minlen=${params.min_read_length} '
        NR % 4 == 1 { h = \$0 }
        NR % 4 == 2 { s = \$0 }
        NR % 4 == 3 { p = \$0 }
        NR % 4 == 0 {
            if (length(s) >= minlen) {
                print h; print s; print p; print \$0
                total += length(s)
                if (total >= max) exit
            }
        }' > probe.fastq 2>> ${sample}.size_probe.log
    echo "probe reads: \$(( \$(wc -l < probe.fastq) / 4 ))" >> ${sample}.size_probe.log
    flye --${params.flye_read_type} probe.fastq -o probe_out -t ${task.cpus} --meta \
        >> ${sample}.size_probe.log 2>&1

    est=0
    method="could not estimate - all reads used"
    if [ -s probe_out/assembly_info.txt ]; then
        # Contigs of 1 kb or more only. In a phage prep the phage is the
        # high-coverage thing, so anything under half the top coverage (usually
        # host DNA) is left out of the estimate.
        read -r total longest <<< "\$(awk 'NR>1 && \$2+0>=1000 {
                n++; len[n]=\$2+0; cov[n]=\$3+0; if (cov[n]>mc) mc=cov[n]
            } END {
                thr = mc/2; s=0; L=0
                for (i=1;i<=n;i++) if (cov[i] >= thr) { s+=len[i]; if (len[i]>L) L=len[i] }
                print s+0, L+0
            }' probe_out/assembly_info.txt)"
        total=\${total:-0}; longest=\${longest:-0}
        if [ "\$total" -gt 0 ]; then
            est=\$total
            method="probe assembly"
            # one dominant contig is a better estimate than the sum plus debris
            if [ \$(( longest * 100 / total )) -ge 90 ]; then
                est=\$longest
                method="probe assembly (longest contig)"
            fi
        fi
    fi

    # ignore an implausible estimate rather than starving the real assembly
    if [ "\$est" -lt ${params.min_plausible_genome} ]; then
        echo "Estimate \$est bp is below --min_plausible_genome ${params.min_plausible_genome}; using all reads instead" >> ${sample}.size_probe.log
        est=0
        method="could not estimate - all reads used"
    fi

    printf 'sample\\testimated_genome_size\\tmethod\\n%s\\t%s\\t%s\\n' "${sample}" "\$est" "\$method" > ${sample}.genome_size.tsv
    exit 0
    """

    stub:
    """
    printf 'sample\\testimated_genome_size\\tmethod\\n${sample}\\t170000\\tprobe assembly (longest contig)\\n' > ${sample}.genome_size.tsv
    touch ${sample}.size_probe.log
    """
}

process COVERAGE_DEPTH {
    tag "$sample"
    label 'minimap2'
    cpus { Math.min(params.threads as int, Runtime.runtime.availableProcessors()) }

    input:
    tuple val(sample), path(genome), path(reads)

    output:
    tuple val(sample), path("${sample}.depth.tsv"), emit: depth

    script:
    """
    minimap2 -ax map-ont -t ${task.cpus} ${genome} ${reads} 2> /dev/null \\
        | samtools sort -@ ${task.cpus} -o aln.bam -
    samtools index aln.bam
    samtools depth -a aln.bam > ${sample}.depth.tsv
    """

    stub:
    """
    printf 'contig_0001\\t1\\t100\\n' > ${sample}.depth.tsv
    """
}

process COVERAGE_STATS {
    tag "$sample"
    label 'python'
    cpus 1
    publishDir "${params.out_dir}/${sample}/coverage", mode: 'copy',
        saveAs: { f -> f.endsWith('.coverage_summary.tsv') ? null : f }

    input:
    tuple val(sample), path(depth)

    output:
    tuple val(sample), path("${sample}.coverage_windows.tsv"), emit: windows
    path "${sample}.coverage_summary.tsv", emit: summary

    script:
    """
    coverage_uniformity.py --depth ${depth} --sample ${sample} \\
        --window ${params.coverage_window} \\
        --out ${sample}.coverage_windows.tsv \\
        --summary ${sample}.coverage_summary.tsv
    """

    stub:
    """
    printf 'contig\\tstart\\tend\\tmean_depth\\tratio_to_median\\tflag\\n' > ${sample}.coverage_windows.tsv
    printf 'contig_0001\\t1\\t500\\t150\\t1.0\\tok\\n' >> ${sample}.coverage_windows.tsv
    printf '%s\\tcontig_0001\\t150\\t100.0\\t0\\tstub\\n' "${sample}" > ${sample}.coverage_summary.tsv
    """
}
