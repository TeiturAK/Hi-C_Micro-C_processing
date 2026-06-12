nextflow.enable.dsl=2

// Discover R1/R2 pairs like SAMPLE_{1,2}.fq.gz under params.reads_dir
Channel
  .fromFilePairs("${params.reads_dir}/*_{1,2}.fq.gz", size: 2, checkIfExists: true)
  .set { read_pairs }

process bwamem {
  tag { sample_id }
  publishDir "${params.outdir}/bwamem", mode: 'copy', overwrite: true

  input:
  tuple val(sample_id), path(reads)

  output:
  tuple val(sample_id), path("${sample_id}.aligned.bam")

  script:
  """
  set -euo pipefail

  singularity exec ${params.bwa_sif} \
    bwa mem \
      ${params.bwamem_flags} \
      -t ${task.cpus} \
      "${params.index}" \
      ${reads} | \
  singularity exec ${params.samtools_sif} \
    samtools view \
      -b \
      -@ ${task.cpus} \
      -o "${sample_id}.aligned.bam" \
      -
  """
}

process pairtools_parse {
  tag { sample_id }
  publishDir "${params.outdir}/pairtools_parse", mode: 'copy', overwrite: true

  input:
  tuple val(sample_id), path(bam)

  output:
  path("${sample_id}.aligned.sorted.pairsam.gz")

  script:
  """
  set -euo pipefail

  singularity exec ${params.pairtools_sif} \
    pairtools parse \
      ${params.pairtools_parse_flags} \
      --chroms-path "${params.chromsizes}" \
      --nproc-in ${task.cpus} \
      --nproc-out ${task.cpus} \
      "${bam}" | \
  singularity exec ${params.pairtools_sif} \
    pairtools sort \
      --tmpdir="${params.tmpdir}" \
      --nproc ${task.cpus} \
      --nproc-in ${task.cpus} \
      --nproc-out ${task.cpus} \
      --output "${sample_id}.aligned.sorted.pairsam.gz"
  """
}

process pairtools_merge {
  tag 'merge_pairsams'
  publishDir "${params.outdir}/pairtools_merge", mode: 'copy', overwrite: true

  input:
  val pairsams

  output:
  path("parsed.merged.pairsam.gz")

  script:
  """
  set -euo pipefail
  singularity exec ${params.pairtools_sif} \
    pairtools merge \
      --tmpdir "${params.tmpdir}" \
      --nproc ${task.cpus} \
      --nproc-in ${task.cpus} \
      --nproc-out ${task.cpus} \
      --output "parsed.merged.pairsam.gz" \
      ${ pairsams.join(' ') }
  """
}

process pairtools_dedup {
  tag 'dedup'
  publishDir "${params.outdir}/pairtools_dedup", mode: 'copy', overwrite: true

  input:
  path merged_pairsams

  output:
  tuple path("parsed.merged.dedup.pairsam.gz"), path("stats.txt")

  script:
  """
  set -euo pipefail
  singularity exec ${params.pairtools_sif} \
    pairtools dedup \
      ${params.pairtools_dedup_flags} \
      --output-stats "stats.txt" \
      --nproc-in ${task.cpus} \
      --nproc-out ${task.cpus} \
      --output "parsed.merged.dedup.pairsam.gz" \
      ${merged_pairsams}
  """
}

process pairtools_split {
  tag 'split'
  publishDir "${params.outdir}/pairtools_split", mode: 'copy', overwrite: true

  input:
  tuple path(dedup_pairsam), path("stats.txt")

  output:
  tuple path("final_valid.pairs.gz"), path("mapped.PT.bam")

  script:
  """
  set -euo pipefail
  singularity exec ${params.pairtools_sif} \
    pairtools split \
      ${params.pairtools_split_flags} \
      --nproc-in ${task.cpus} \
      --nproc-out ${task.cpus} \
      --output-pairs "final_valid.pairs.gz" \
      --output-sam \
      - \
      ${dedup_pairsam} | \
  singularity exec ${params.samtools_sif} \
    samtools view \
      -@ ${task.cpus} \
      -bS | \
  singularity exec ${params.samtools_sif} \
    samtools sort \
      -@ ${task.cpus} \
      -T "${params.tmpdir}" \
      -o "mapped.PT.bam"
  """
}

process samtools_index {
  tag 'index'
  publishDir "${params.outdir}/pairtools_split", mode: 'copy', overwrite: true

  input:
  path bam

  output:
  path "mapped.PT.bam.csi"

  script:
  """
  set -euo pipefail
  singularity exec ${params.samtools_sif} \
    samtools index \
    -@ ${task.cpus} \
    -c \
    ${bam}
  """
}

workflow {
  main:
    bwamem_out = bwamem(read_pairs)
    pairtools_parse_out = pairtools_parse(bwamem_out)
    pairsams_to_merge_out = pairtools_parse_out.collect()
    pairsams_to_merge_out.view()
    merged_pairsams_out = pairtools_merge(pairsams_to_merge_out)
    dedup_pairsams_out = pairtools_dedup(merged_pairsams_out)
    split_out = pairtools_split(dedup_pairsams_out)
    mapped_bam = split_out.map { pairs, bam -> bam }
    samtools_index(mapped_bam)
}
