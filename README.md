# Hi-C and Micro-C processing

Nextflow workflow for documenting and reproducing the main Hi-C/Micro-C read processing steps used for the chromatin processing in the article:

**The Norway spruce and Scots pine genomes shed light on conifer genome innovation, organisation and climate adaptation**

The processing steps are based on the Dovetail Micro-C FASTQ-to-BAM documentation:

https://dovetail-analysis.readthedocs.io/en/latest/data_processing/fastq_to_bam.html

The workflow follows the same general processing logic, with the addition of a merge step for datasets split across several sequencing lanes. This was needed for the very large *Picea abies* and *Pinus sylvestris* Hi-C/Micro-C datasets, where sufficient depth for 3D genome analysis required sequencing on the order of billions of read pairs. The workflow therefore maps each FASTQ pair separately with bwa mem, processes each alignment with pairtools, and then merges the parsed files before duplicate marking and final BAM/pairs generation. This avoids having to map all reads in one very large job, which would be impractical even on HPC systems.

## Repository structure

```text
Hi-C_Micro-C_processing/
├── config/
│   └── nextflow.config      # Project-specific paths, parameters, containers, and SLURM settings
├── pipeline/
│   └── main.nf              # Nextflow workflow
├── LICENSE
└── README.md
```

## Processing overview

The main steps are:

1. Align paired-end reads to the reference genome with `bwa mem`
2. Convert SAM to BAM with `samtools view`
3. Parse paired alignments with `pairtools parse`
4. Sort parsed pairs with `pairtools sort`
5. Merge parsed `.pairsam` files across input pairs
6. Mark PCR duplicates with `pairtools dedup`
7. Split the deduplicated `.pairsam` file into:

   * final valid pairs file
   * BAM file
8. Sort the final BAM file with `samtools sort`
9. Index the final BAM file with `samtools index`

The resulting `.pairs.gz` and BAM files can then be used for downstream Hi-C/Micro-C contact map generation and 3D genome analysis.

## Input files

The workflow expects paired-end FASTQ files in the directory specified by:

```
params.reads_dir
```

Input files are detected using the pattern:

```
*_{1,2}.fq.gz
```

For example:

```
sampleA_1.fq.gz
sampleA_2.fq.gz
```

## Running the workflow

Example command:

```
nextflow run pipeline/main.nf \
  -c config/nextflow.config \
  -profile slurm
```

The workflow is configured for SLURM execution in `config/nextflow.config`.

## Configuration

Project-specific settings are defined in:

```
config/nextflow.config
```

The current config file is configured for the *Pinus sylvestris* genome as an example. 

The config includes:

* input FASTQ directory
* output directory
* Nextflow work directory
* temporary directory
* BWA reference index
* chromosome sizes file
* BWA-MEM parameters
* pairtools parameters
* Singularity container paths
* SLURM account and resource settings

The current BWA-MEM settings are:

```
-5SP -T0
```

The current `pairtools parse` settings are:

```
--min-mapq 20 --walks-policy 5unique --max-inter-align-gap 30
```

These settings follow the general Dovetail processing strategy.

## Main outputs

The main output directory is set by:

```
params.outdir
```

The workflow writes results into separate output folders:

```
bwamem/
pairtools_parse/
pairtools_merge/
pairtools_dedup/
pairtools_split/
```

The most important final outputs are:

```
final_valid.pairs.gz
mapped.PT.bam
mapped.PT.bam.csi
stats.txt
```

where:

* `final_valid.pairs.gz` contains the processed contact pairs
* `mapped.PT.bam` contains the final processed BAM alignments
* `mapped.PT.bam.csi` is the BAM index
* `stats.txt` contains duplicate statistics from `pairtools dedup`

## Notes

For details on the upstream processing rationale and command structure, see the Dovetail documentation linked above.
