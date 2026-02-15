# haplovar

haplovar.sh is an end-to-end SARS-CoV-2 long-read haplotyping workflow that processes barcode FASTQ files to detect and resolve mixed viral populations into haplotype-specific consensus sequences. It filters high-quality spike-spanning reads, maps them to the reference genome, calls variants, identifies positions of variation, and uses those positions to cluster reads into distinct haplotype groups. For each haplotype with enough support, it generates consensus genomes using ARTIC/Nextflow. Optionally, it can run phylogenetic analysis of haplotypes.
