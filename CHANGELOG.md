# Changelog

The release workflow uses the section of a version as its release notes.

## v0.11.0

First version of this fork, based on OpenGene/fastv v0.10.0.

**The reported numbers change**: compare results with v0.10.0 before replacing it, especially if they feed a model or a threshold.

### Memory
- The k-mer index and the bloom filter follow the size of the input files, instead of 4 GB and 512 MB.
- New option `-m/--max_memory`: `auto` (default) or a limit in MB.

### Fixes that change the numbers
- The last k-mer of each read segment was never scanned.
- About 26 k-mers were lost or wrong after each N, in reads and genomes.
- Reads were lost at the 3' end of genomes.
- The last partially covered bin of an alignment was not counted, and the first one could be wrong depending on the compiler.
- `coverage_rate` compared the bases of a bin, not its mean depth, to `-d`.
- Hits of the k-mer collection were lost when `-g` was also given.
- Hits were lost at random with several threads.

### Other fixes
- A truncated or corrupted FASTQ stops fastv with an error code, instead of giving a partial report.
- `-o` was always empty when only `-c` was given.
- Counts were shifted by a genome without k-mer in the k-mer collection.
- Infinite loop on long name lines in the k-mer collection, crash on very short genomes, genomes ignored after an all-N one.
- Read1/read2 order in paired-end output, invalid JSON with quotes in genome names.
