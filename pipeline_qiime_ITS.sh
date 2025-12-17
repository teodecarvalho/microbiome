#!/bin/bash

# All commands were executed in a docker container:
# docker run -v $PWD:/data --rm quay.io/qiime2/core:2023.5 /bin/bash -c "$1"

download_unite=false
prepare_unite_database=false
train_classifier=false
import_data=false
demux=false
quality_filter=false
denoise=true
classify_features=true
generate_tree=false
calculate_diversity=false
denovo_clustering=false
convert_tables=false


cpu_cores=18
#cpu_cores=6
if [ "$1" ]; then
    cpu_cores=$1
fi


if [ "$download_unite" = true ]; then
	echo "Downloading the UNITE database v10.0"
	# https://dx.doi.org/10.15156/BIO/2959336
	# V 10.0
	wget https://s3.hpc.ut.ee/plutof-public/original/db1d6ddb-a35d-48c5-8b1a-ad9dd3310c6d.tgz
	mkdir -p UNITE
	mv db1d6ddb-a35d-48c5-8b1a-ad9dd3310c6d.tgz ./UNITE/
	cd UNITE
	tar -zxvf db1d6ddb-a35d-48c5-8b1a-ad9dd3310c6d.tgz
	cd ../
fi

if [ "$prepare_unite_database" = true ]; then
	echo "Preparing database"
	unite_raw='UNITE/developer/sh_refs_qiime_ver10_dynamic_04.04.2024_dev.fasta'
	unite_uppercase='UNITE/sh_refs_qiime_ver10_dynamic_04.04.2024_dev_uppercase.fasta'
	unite_taxonomy='UNITE/developer/sh_taxonomy_qiime_ver10_dynamic_04.04.2024_dev.txt'

	awk '/^>/ {print($0)}; /^[^>]/ {print(toupper($0))}' "$unite_raw" | tr -d ' ' > "$unite_uppercase"

	qiime tools import \
		--type FeatureData[Sequence] \
 		--input-path "$unite_uppercase" \
 		--output-path UNITE/unitedb_seqs.qza

	qiime tools import \
 		--type FeatureData[Taxonomy] \
 		--input-path "$unite_taxonomy" \
 		--output-path ./UNITE/unitedb_taxonomy.qza \
 		--input-format HeaderlessTSVTaxonomyFormat
fi

if [ "$train_classifier" = true ]; then
	echo "Training classifier"
	qiime feature-classifier fit-classifier-naive-bayes \
 		--i-reference-reads ./UNITE/unitedb_seqs.qza \
 		--i-reference-taxonomy ./UNITE/unitedb_taxonomy.qza \
 		--o-classifier unite_ver10_dynamic_classifier.qza
fi

if [ "$import_data" = true ]; then
	echo "Importing data into QIIME"
	qiime tools import \
		--type MultiplexedSingleEndBarcodeInSequence \
		--input-path ./original_data/sequences.fastq.gz \
		--output-path multiplexed-seqs.qza
fi

if [ "$demux" = true ]; then
    echo "Demuxing"
    qiime cutadapt demux-single \
        --i-seqs multiplexed-seqs.qza \
        --m-barcodes-file ./original_data/sample-metadata.tsv \
        --m-barcodes-column BarcodeSequence \
        --p-cores $cpu_cores \
        --o-per-sample-sequences per-sample-sequences.qza \
        --o-untrimmed-sequences untrimmed-sequences.qza

    qiime demux summarize \
        --i-data per-sample-sequences.qza \
        --o-visualization per-sample-sequences.qzv
fi


if [ "$quality_filter" = true ]; then
    echo "Quality filtering"
    qiime quality-filter q-score \
        --i-demux per-sample-sequences.qza \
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
        --p-trunc-len 215 \
        --p-n-threads $cpu_cores \
        --o-representative-sequences representative-sequences.qza \
        --o-table table.qza \
        --o-denoising-stats denoising-stats.qza
    qiime feature-table summarize \
        --i-table table.qza \
        --o-visualization table.qzv \
        --m-sample-metadata-file ./original_data/sample-metadata.tsv
    qiime feature-table tabulate-seqs \
        --i-data representative-sequences.qza \
        --o-visualization representative-sequences.qzv
    qiime metadata tabulate \
        --m-input-file denoising-stats.qza \
        --o-visualization denoising-stats.qzv
    qiime tools export \
	--input-path table.qza \
	--output-path exported-feature-table
    biom convert \
	-i exported-feature-table/feature-table.biom \
	-o exported-feature-table/feature-table.tsv \
	--to-tsv
fi

if [ "$classify_features" = true ]; then
	echo "Classifying features"
	qiime feature-classifier classify-sklearn \
		--i-classifier unite_ver10_dynamic_classifier.qza \
  		--i-reads representative-sequences.qza \
  		--o-classification taxonomy.qza
     	
	qiime metadata tabulate \
        	--m-input-file taxonomy.qza \
        	--o-visualization taxonomy.qzv
	qiime tools export \
  		--input-path taxonomy.qza \
  		--output-path exported-taxonomy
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
        --p-sampling-depth 70000 \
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

if [ "$denovo_clustering" = true ]; then
    echo "De novo clustering"
    qiime vsearch cluster-features-de-novo \
        --i-table table.qza \
        --i-sequences representative-sequences.qza \
        --p-threads 0 \
        --p-perc-identity 0.97 \
        --o-clustered-table table-dn-97.qza \
        --o-clustered-sequences rep-seqs-dn-97.qza
fi

if [ "$convert_tables" = true ]; then
    qiime tools export \
        --input-path table-dn-97.qza \
        --output-path ./exported/table-dn-97
    biom convert \
        -i ./exported/table-dn-97/feature-table.biom \
        -o ./exported/table-dn-97.tsv \
        --to-tsv
    qiime tools export \
        --input-path ./table.qza \
        --output-path ./exported/table
    biom convert \
        -i ./exported/table/feature-table.biom \
        -o ./exported/table.tsv \
        --to-tsv
    qiime tools export \
        --input-path ./taxonomy.qza \
        --output-path ./exported/taxonomy
fi