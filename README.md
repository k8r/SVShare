# SVShare

A tool for calling, comparing, filtering, and annotating structural variants across samples, as a first look before closer analysis.

## Development Setup

A [Conda](https://docs.conda.io/) environment configuration is provided for convenience.

```bash
conda env create -f environment.yml
conda activate svshare
```

## Workflow

SVShare is organized into two main stages: **Analyze** and **Report**.

### Analyze

1. **Provide BAM or CRAM files** for each sample.
2. **Run Sniffles2 and cuteSV** on each sample to identify structural variants.
3. **Use Jasmine to group calls of the same SV** across both callers and all samples, and save the results in a SQLite database.
4. **Compare structural variants against gnomAD and CoLoRSdb** to determine how common or rare they are in the population.
5. **Use BEDTools with gene annotations** to identify affected genes and genomic regions.
6. **Save the complete analysis results.**

### Report

Filter the analysis results and write the SVs that pass as an HTML report or a TSV table. SVShare provides default filters to highlight rare structural variants shared across samples. Users can adjust these filters for their own analysis.

## Command-Line Interface

Run SVShare from the repo root as `python3 -m svshare <command> [options]`, where the command is `analyze` or `report`.

### Analyze

```bash
python3 -m svshare analyze \
  --samples sample1.bam sample2.bam sample3.bam \
  --reference GRCh38.fa \
  --output results/ \
  --gnomad gnomad.v4.1.sv.sites.vcf.gz \
  --colorsdb CoLoRSdb.GRCh38.v1.2.0.pbsv.jasmine.vcf.gz \
  --gencode gencode.v50.annotation.gtf.gz
```

All three are optional, but recommended.

- `--gnomad`: the gnomAD v4.1 SV sites VCF, for looking up how common each SV is.
  - Download it from the [gnomAD downloads page](https://gnomad.broadinstitute.org/downloads), with its `.tbi` index in the same directory.
- `--colorsdb`: the CoLoRSdb GRCh38 `pbsv.jasmine` VCF, also for looking up how common each SV is.
  - Download it from [CoLoRSdb v1.2.0 on Zenodo](https://zenodo.org/records/14814308), with its `.tbi` index in the same directory.
  - It's built from long reads, so it includes SVs that gnomAD's short reads miss, such as many insertions and SVs in repetitive regions.
- `--gencode`: GENCODE's human gene annotation, for finding which genes each SV overlaps and where in each gene: the promoter, untranslated regions (UTRs), coding sequence (CDS), start and stop codons, introns, and the exons of non-coding transcripts.
  - Download `gencode.v50.annotation.gtf.gz` from the [GENCODE human releases page](https://www.gencodegenes.org/human/).
  - Each gene found is also given a readable name from [HGNC](https://www.genenames.org/), a summary of what it does from [NCBI Gene](https://www.ncbi.nlm.nih.gov/gene/), and dosage sensitivity scores from the [ClinGen Dosage Sensitivity Map](https://dosage.clinicalgenome.org/). These come from `svshare/data/gene_info.tsv`, which is included with SVShare; to refresh it, run `python3 scripts/build_gene_info.py`.

Two more options tune cuteSV:

- `--platform`: `hifi`, `ont`, or `clr`. cuteSV uses its recommended settings for the platform. By default it's read from the aligner command in each BAM's header; pass it if that fails.
- `--cutesv-min-support`: the fraction of a sample's mean read depth that must support an SV for cuteSV to call it (default: 0.3), e.g. 3 reads at 10× depth.

### Report

`report` takes the database `analyze` wrote. Without additional options, it writes an HTML report of the SVs that pass the default filters below:

```bash
python3 -m svshare report results/svshare.db
```

Choose the output with `--format`:

- `html` (default): written to `report.html` next to the database.
- `tsv`: a table with one row per SV, written to `report.tsv` next to the database.

Pass `--output` to name the report or write it elsewhere, e.g. to keep reports made with different filters.

Available filter options:

```text
--caller-support {sniffles2,cutesv,both,any}   Default: any
--sv-type {DEL,DUP,INS,INV,BND,any}            Default: any
--max-frequency <number>                       Default: 0.01
--min-samples <number>                         Default: 2
--genes <gene1>,<gene2>,...
--gene-file <file>
--overlaps-any-gene
--region <genomic-region>
--near-reference-gap {exclude,include,only}    Default: exclude
```

`--caller-support` and `--min-samples` work together: an SV passes if it meets `--caller-support` in at least `--min-samples` samples. In a sample, it meets `--caller-support` if `sniffles2` or `cutesv` called it there (whether or not the other caller also did), if `both` callers did, or, for `any`, if either did.

`--max-frequency` filters SVs by how common they are. An SV's allele frequency in gnomAD or CoLoRSdb is the fraction of chromosomes in that database's population that carry it, from 0 to 1. An SV passes if, in each database, its frequency is at most `--max-frequency` or it isn't found there.

`--genes` keeps SVs that overlap the promoter (the 2,000 bp upstream of a transcript's start), exons, or introns of at least one of the listed genes. Genes can be given by symbol (`BRCA1`) or Ensembl ID (`ENSG00000012048`, with or without its version), in any case.

For longer gene lists, users can provide a text file:

```bash
python3 -m svshare report results/svshare.db \
  --gene-file genes.txt
```

The gene list file should contain **one gene symbol or Ensembl ID per line** with no header:

```text
BRCA1
BRCA2
TP53
PALB2
```

`--overlaps-any-gene` keeps SVs that overlap the promoter, exons, or introns of any gene.

`--region` keeps SVs that overlap a region given as `<chrom>:<start>-<end>`, e.g. `chr17:43044295-43125483`.

`--near-reference-gap` handles SVs within 1,000 bp of a gap in the reference, a stretch of unknown sequence written as N's. Reads can't align to a gap, so SVs there are usually artifacts of the gap's placeholder length. By default they're left out; `include` keeps them and `only` keeps just them. The report's `near_reference_gap` column describes how close each one is.

## Credits

SVShare is built on these tools and datasets. If you use SVShare in your work, please cite them.

| Tool or dataset | Used for | Cite |
|---|---|---|
| [mosdepth](https://github.com/brentp/mosdepth) | Read depth | Pedersen & Quinlan, *Bioinformatics* 2018. [doi:10.1093/bioinformatics/btx699](https://doi.org/10.1093/bioinformatics/btx699) |
| [Sniffles2](https://github.com/fritzsedlazeck/Sniffles) | SV calls | Smolka et al., *Nat Biotechnol* 2024. [doi:10.1038/s41587-023-02024-y](https://doi.org/10.1038/s41587-023-02024-y) |
| [cuteSV](https://github.com/tjiangHIT/cuteSV) | SV calls | Jiang et al., *Genome Biol* 2020. [doi:10.1186/s13059-020-02107-y](https://doi.org/10.1186/s13059-020-02107-y) |
| [bcftools](https://samtools.github.io/bcftools/) | Dropping calls | Danecek et al., *GigaScience* 2021. [doi:10.1093/gigascience/giab008](https://doi.org/10.1093/gigascience/giab008) |
| [Jasmine](https://github.com/mkirsche/Jasmine) | Grouping calls | Kirsche et al., *Nat Methods* 2023. [doi:10.1038/s41592-022-01753-3](https://doi.org/10.1038/s41592-022-01753-3) |
| [bedtools](https://bedtools.readthedocs.io/) | Finding genes | Quinlan & Hall, *Bioinformatics* 2010. [doi:10.1093/bioinformatics/btq033](https://doi.org/10.1093/bioinformatics/btq033) |
| [gnomAD](https://gnomad.broadinstitute.org/) | How common | Collins et al., *Nature* 2020. [doi:10.1038/s41586-020-2287-8](https://doi.org/10.1038/s41586-020-2287-8) |
| [CoLoRSdb](https://colorsdb.org/) | How common | CoLoRS, CoLoRSdb v1.2.0, Zenodo 2025. [doi:10.5281/zenodo.14814308](https://doi.org/10.5281/zenodo.14814308) |
| [GENCODE](https://www.gencodegenes.org/human/) | Genes and transcripts | Mudge et al., *Nucleic Acids Res* 2025. [doi:10.1093/nar/gkae1078](https://doi.org/10.1093/nar/gkae1078) |
| [HGNC](https://www.genenames.org/) | Gene names | Seal et al., *Nucleic Acids Res* 2023. [doi:10.1093/nar/gkac888](https://doi.org/10.1093/nar/gkac888) |
| [NCBI Gene](https://www.ncbi.nlm.nih.gov/gene/) | Gene summaries | Brown et al., *Nucleic Acids Res* 2015. [doi:10.1093/nar/gku1055](https://doi.org/10.1093/nar/gku1055) |
| [ClinGen](https://dosage.clinicalgenome.org/) | Dosage scores | Rehm et al., *N Engl J Med* 2015. [doi:10.1056/NEJMsr1406261](https://doi.org/10.1056/NEJMsr1406261) |

gnomAD v4's SV paper isn't out yet, so this cites the 2020 gnomAD SV paper.
