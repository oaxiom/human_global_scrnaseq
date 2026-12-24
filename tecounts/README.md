# human_global_scrnaseq

This directory contains all of the scripts used to download and process the scRNA-seq data.
The data set is very large, several terabytes in size, and processing this amount of data requires a fairly
capable cluster computer environment.

## Tools

* STAR aligner
* samtools
* fasterq-dump
* te_counter (https://github.com/oaxiom/te_counter)

## Scripts

Analysis scripts are in starsolo/ tecounts/ geo/ folders.

Note that there are *.sh copies inside each folder. These are resolved from symlinks when I copied off the cluster.

