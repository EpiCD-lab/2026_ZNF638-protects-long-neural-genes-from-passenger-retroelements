# ZNF638 protects long neural genes from passenger retroelements (Ong et al, 2026)

## Contents

- [Softwares](#softwares)
- [Intronic retroelements occupancy analysis](#intronic-retroelements-occupancy-analysis)
- [Characterisation of intronic retroelements in neural genes](#characterisation-of-intronic-retroelements-in-neural-genes)
- [Phylogenetic analysis](#phylogenetic-analysis)
- [GWAS analysis](#gwas-analysis)
- [Bulk RNA short-read sequencing](#bulk-rna-short-read-sequencing)
- [CUT&RUN sequencing analysis](#cutrun-sequencing-analysis)
- [Native RIP-seq analysis](#native-rip-seq-analysis)

## Softwares

| Tool | Version |
|---|---|
| STAR | 2.6.0 |
| SAMtools | 1.976 |
| DeepTools | 2.5.4 |
| Subread | 1.6.378 |
| DESeq2 | 1.38.379 |
| Bowtie2 | 2.4.5 |
| HOMER | 4.10 |

## Intronic retroelements occupancy analysis


## Characterisation of intronic retroelements in neural genes

Brain-enriched genes were defined as genes with elevated expression in the brain and were downloaded from the Human Protein Atlas. The introns.bed files for each gene category were obtained with gencode_regions (https://github.com/saketkc/gencode_regions). Total intronic length was computed, log10-transformed and plotted in RStudio (see script: ).

Intronic retroelements were obtained for "brain-enriched genes" and "other genes" by intersecting the introns.bed files with the GTF files containing the retroelement (retrotransposons, retrogenes and processed pseudogenes) annotation.

```bash
bedtools intersect -a <introns.bed> -b <GRCh38_GENCODE_REs.gtf> > <intronic_REs.bed>
```

The number of intronic sense and antisense retroelements was obtained by counting the intersections between the introns.bed and the retroelement GTF, and introns without retroelements were filtered out before plotting (see script: ).

```bash
bedtools intersect -a <GRCh38_GENCODE_REs.gtf> -b <introns.bed> -s -c > <sense_intronic_REs.bed>
bedtools intersect -a <GRCh38_GENCODE_REs.gtf> -b <introns.bed> -S -c > <antisense_intronic_REs.bed>
```

## Phylogenetic analysis


## Integrated analysis of brain-specific regulatory effects at the ZNF638 locus


## Bulk RNA short-read sequencing

### Read alignment and count

Reads were aligned against the hg38 reference genome using STAR aligner. For gene transcriptomic analysis, parameters were set to allow for multimapping (`--outFilterMultimapNmax 100` & `--winAnchorMultimapNmax 200`). The resulting BAM files were indexed using SAMtools and coverage was computed using DeepTools bamCoverage to visually inspect the bigWig files on Integrative Genomics Viewer (IGV). Transposable element transcript analysis was performed using both multimapping and uniquely mapping read approaches, the latter employing different parameters set during STAR alignment (`--outFilterMultimapNmax 1` & `--outFilterMismatchNoverLmax 0.03`). The BAM files were further processed with featureCounts from Subread to obtain read counts per gene_id. This was performed using the Snakemake pipeline Bulk-RNAseq_analysis.sn.

```bash
# The pipeline was run using:
snakemake -s Bulk-RNAseq_analysis.sn -j 6 --latency-wait 120 --rerun-incomplete

# Followed by:
featureCounts -s2 -F GTF -g gene_id -a <genome_annotation.gtf> -o <output.txt> <input.bam>
```

### Differential expression analysis

featureCounts outputs were processed in R using DESeq2 to perform gene and transposable element differential expression analysis on median-of-ratios-normalised counts (see script: Bulk_RNAseq_DEA_DESeq2_example.Rmd).

## CUT&RUN sequencing analysis

Paired-end CUT&RUN reads were aligned against the hg38 reference genome using Bowtie2 with parameters: `--local --very-sensitive-local --no-mixed --no-discordant --phred33 -I 10 -X 700`. Outputs were converted into BAM files using SAMtools, filtering for read quality above 10 (MAPQ > 10). Using bamCoverage from DeepTools, bigWig files were generated for visual inspection on IGV and heatmap plotting (see below). DNA-binding peak calling was performed with findPeaks from the HOMER suite. Differential enrichment analysis was conducted with getDifferentialPeaks between the control and the knockdown (KD) conditions.

```bash
# Creation of tag directories for both control and target samples
makeTagDirectory <output_tag_dir> <input.bam>

# Peak calling over the control background
findPeaks <target_tagDir> -style histone -region -minDist 1000 -size 300 -o <output_peaks_list.txt> -i <control_tagDir>

# Differential enrichment analysis
getDifferentialPeaks <output_peaks_list.txt> <KD_tag_dir> <control_tag_dir> -F 3 > <diff_peaks.txt>
```

### CUT&RUN heatmaps

CUT&RUN peaks were plotted into heatmaps using DeepTools as follows:

```bash
computeMatrix reference-point -S <big.wig1> <big.wig2> ... --referencePoint center -R <target_genomic_region_coordinates.bed> --missingDataAsZero -b 10000 -a 10000 -o <output_matrix>

# heatmaps were created without clustering
plotHeatmap -m <output_matrix> --sortRegions descend --plotFileFormat pdf -o <output.pdf>

# or with clustering
plotHeatmap -m <output_matrix> --sortRegions descend --plotFileFormat pdf --kmeans 2 --clusterUsingSamples <sample to base the clustering on> -o <output.pdf>
```

## Native RIP-seq analysis

Paired-end immunoprecipitated native RNA from the ZNF638 KD complementation experiment was aligned against the hg38 reference genome using STAR aligner. Similarly to the bulk RNA analysis, aligned reads were both multi- and uniquely mapped (see parameters above). BAM files were sorted and converted into bigWigs using DeepTools bamCoverage (see Bulk-RNAseq_analysis.sn). Similarly to the bulk RNA analysis, the reads were counted using featureCounts from Subread on uniquely mapping reads for genes and transposable elements, keeping track of strandedness with `-s 2`. "Differential RNA-ZNF638 association" analysis was performed using DESeq2 in R on median of ratios. Gene and TE datasets were merged and a DESeq object was computed before being subsetted for retrotransposons, retrogenes and processed pseudogenes. The filtered DESeq object was segmented into different contrasts: comparing WT-complemented ZNF638 KD to empty vector, dRS-complemented to empty vector and, finally, WT-complemented to dRS-complemented.

### RIP-seq heatmaps

Prior to plotting heatmaps, the signal of the empty vector was subtracted from the corresponding experimental replicates of both WT- and dRS-complemented signals. This was achieved using bigwigCompare `--operation subtract` from DeepTools.

```bash
bigwigCompare -b1 <WT_rep#.bw> -b2 <EV_rep#.bw> --operation subtract --binSize 10 -o <WTvsEV_Rep#_diff.bw>

computeMatrix scaled-region -S <WTvsEV_Rep1_diff.bw> <WTvsEV_Rep2_diff.bw> ... -R <target_genomic_region_coordinates.bed> --missingDataAsZero -b 2000 -a 2000 --regionBodyLength 6000 -o <output_matrix>

# heatmaps were created without clustering
plotHeatmap -m <output_matrix> --heatmapWidth 7 --colorMap RdBu_r --zMin -3 --zMax 3 -o <heatmap.pdf>
```
