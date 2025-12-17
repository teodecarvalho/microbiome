#!/bin/bash

# All commands were executed in a docker container:
# docker run -v $PWD:/data --rm quay.io/qiime2/amplicon:2025.7 /bin/bash -c "$1"

import_data=false
demux=false
quality_filter=false
denoise=false
generate_tree=false
calculate_diversity=false
classify_features=true
denovo_clustering=false
export_alpha=false

# Set this variable according to the number of available processors
# in your machine
cpu_cores=18

if [ "$1" ]; then
    cpu_cores=$1
fi

if [ "$import_data" = true ]; then
    echo "Importing data into QIIME"
    qiime tools import \
        --type MultiplexedSingleEndBarcodeInSequence \
        --input-path sequences.fastq.gz \
        --output-path multiplexed-seqs.qza
fi

if [ "$demux" = true ]; then
    echo "Demuxing"
    qiime cutadapt demux-single \
        --i-seqs multiplexed-seqs.qza \
        --m-barcodes-file sample-metadata.tsv \
        --m-barcodes-column BarcodeSequence \
        --p-cores $cpu_cores \
        --o-per-sample-sequences per-sample-sequences.qza \
        --o-untrimmed-sequences untrimmed-sequences.qza
fi

if [ "$import_data" = true ] && [ "$demux" = true ]; then
    qiime demux summarize \
        --i-data per-sample-sequences.qza \
        --o-visualization per-sample-sequences.qzv
fi

if [ "$quality_filter" = true ]; then
    echo "Quality filtering"
    qiime quality-filter q-score \
        --i-demux per-sample-sequences.qza \
        --p-min-quality 20 \
        --p-min-length 100 \
        --o-filtered-sequences demux-filtered.qza \
        --o-filter-stats demux-filter-stats.qza
fi

if [ "$quality_filter" = true ]; then
    qiime metadata tabulate \
        --m-input-file demux-filter-stats.qza \
        --o-visualization demux-filter-stats.qzv
fi

if [ "$denoise" = true ]; then
    echo "Denoising"
    qiime dada2 denoise-single \
        --i-demultiplexed-seqs demux-filtered.qza \
        --p-trim-left 35 \
        --p-trunc-len 250 \
        --p-n-threads $cpu_cores \
        --o-representative-sequences representative-sequences.qza \
        --o-table table.qza \
        --o-denoising-stats denoising-stats.qza
    qiime feature-table summarize \
        --i-table table.qza \
        --o-visualization table.qzv \
        --m-sample-metadata-file sample-metadata.tsv
    qiime feature-table tabulate-seqs \
        --i-data representative-sequences.qza \
        --o-visualization representative-sequences.qzv
    qiime metadata tabulate \
        --m-input-file denoising-stats.qza \
        --o-visualization denoising-stats.qzv
fi

if [ "$generate_tree" = true ]; then
    echo "Generating phylogenetic tree"
    qiime phylogeny align-to-tree-mafft-fasttree \
        --i-sequences representative-sequences.qza \
        --p-n-threads auto \
        --o-alignment aligned-rep-seqs.qza \
        --o-masked-alignment masked-aligned-rep-seqs.qza \
        --o-tree unrooted-tree.qza \
        --o-rooted-tree rooted-tree.qza
fi

if [ "$calculate_diversity" = true ]; then
    echo "Calculating diversity"
    qiime diversity core-metrics-phylogenetic \
        --i-phylogeny rooted-tree.qza \
        --i-table table.qza \
        --p-sampling-depth 48000 \
        --p-n-jobs-or-threads auto \
        --m-metadata-file sample-metadata.tsv \
        --output-dir core-metrics-results
    qiime diversity alpha-group-significance \
        --i-alpha-diversity core-metrics-results/faith_pd_vector.qza \
        --m-metadata-file sample-metadata.tsv \
        --o-visualization core-metrics-results/faith-pd-group-significance.qzv
    qiime diversity alpha-group-significance \
        --i-alpha-diversity core-metrics-results/evenness_vector.qza \
        --m-metadata-file sample-metadata.tsv \
        --o-visualization core-metrics-results/evenness-group-significance.qzv
    qiime diversity alpha-group-significance \
        --i-alpha-diversity core-metrics-results/shannon_vector.qza \
        --m-metadata-file sample-metadata.tsv \
        --o-visualization core-metrics-results/shannon-group-significance.qzv
    qiime diversity alpha-group-significance \
        --i-alpha-diversity core-metrics-results/observed_features_vector.qza \
        --m-metadata-file sample-metadata.tsv \
        --o-visualization core-metrics-results/observed_features-group-significance.qzv
fi

if [ "$export_alpha" = true ]; then
    echo "Exporting alpha diversity"
    qiime tools export \
        --input-path "./core-metrics-results/faith_pd_vector.qza" \
        --output-path exported
fi

if [ "$classify_features" = true ]; then
    echo "Classifying features"
    CLASSIFIER="gg2-2024.09-515f-806r-nb.qza"
    if [ ! -f "$CLASSIFIER" ]; then
       echo "Downloading Greengenes2 classifier ($CLASSIFIER)..."
       wget -O "$CLASSIFIER" \
       "https://data.qiime2.org/classifiers/sklearn-1.4.2/greengenes2/2024.09.backbone.v4.nb.sklearn-1.4.2.qza"
    else
       echo "Classifier already exists. Skipping download."
    fi
         
    qiime feature-classifier classify-sklearn \
        --i-classifier gg2-2024.09-515f-806r-nb.qza \
        --i-reads representative-sequences.qza \
        --p-n-jobs 0 \
        --o-classification taxonomy.qza
    qiime metadata tabulate \
        --m-input-file taxonomy.qza \
        --o-visualization taxonomy.qzv
    
fi

if [ "$denovo_clustering" = true ]; then
    echo "De novo clustering"
    qiime vsearch cluster-features-de-novo \
        --i-table table.qza \
        --i-sequences representative-sequences.qza \
        --p-threads 0 \
        --p-perc-identity 0.97 \
        --o-clustered-table table-dn-97.qza \
        --o-clustered-sequences rep-seqs-dn-97.qza
    qiime tools export \
        --input-path table-dn-97.qza \
        --output-path exported
    biom convert \
        -i exported/feature-table.biom \
        -o exported/feature-table_97.tsv \
        --to-tsv
    qiime tools export \
        --input-path taxonomy.qza \
        --output-path ./
    
fi

