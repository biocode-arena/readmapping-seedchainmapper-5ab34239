# SeedChainMapper

## Algorithm

SeedChainMapper is an original seed-and-chain mapper written in C++17.
The reference is encoded as 2-bit bases and indexed by all 15-mers in a
sorted array with an open-addressing hash table mapping each distinct
15-mer to its occurrence range. K-mers occurring more than 64 times are
treated as uninformative and skipped.

For each read, both the forward sequence and its reverse complement are
searched. Seed positions are sampled every base for reads up to 250 bp,
every 4 bases up to 2000 bp, and every 16 bases for longer reads.
Seed hits are chained by a dynamic program that maximises the number of
hits on one contig, requiring overlapping seeds to share a diagonal and
disjoint seeds to be disjoint in both query and reference, with a
diagonal slack that grows with the query gap. Overlapping anchors are
merged into blocks. The alignment is then built segment by segment:
free-start alignment for the leading part, exact matches for anchor
blocks, affine-gap Needleman-Wunsch alignment for gaps between blocks,
and free-end alignment for the trailing part. Scoring is match +2,
mismatch -3, gap open -10, gap extension -2. Placements are accepted
only if identity, aligned fraction, indel fraction and chain length
pass technology-specific thresholds (Illumina, HiFi and ONT use
different thresholds). A second-best chain outside the best locus is
aligned when present; MAPQ is derived from the score difference
between the best and second-best alignments, capped at 60, and is 60
when no competing alignment is found. For paired reads, an unmapped or
low-MAPQ mate is retried only within 3 kb of a uniquely mapped mate
(MAPQ at least 60), on the opposite strand. Output is plain SAM with
mate flags, proper-pair flags, and reverse-complemented SEQ with
reversed QUAL for reverse-strand records.

## Workflow

Inputs are a reference FASTA, a tab-separated manifest with columns
sample, tech and files (FASTQ paths relative to the manifest), and a
thread count, passed as `mapper/run.sh <ref.fa> <manifest.tsv>
<out.sam> <threads>`. Stages are: build the 15-mer index from the
reference; read FASTQ records in batches of 2000 (gzip or plain,
using a self-contained DEFLATE reader in `src/inflate.hpp`); map each
read with the seed, chain and segmented alignment described above,
using a thread pool over each batch; apply paired rescue; and write
SAM records in input order. Source files are `src/mapper.cpp` (index,
chaining, assembly, manifest and SAM output), `src/align.hpp`
(affine-gap alignment) and `src/inflate.hpp` (gzip/DEFLATE reader).
`build.sh` compiles `src/mapper.cpp` with `g++ -O3 -std=c++17
-pthread`; `run.sh` builds the binary if needed and runs it.
`tool.json` declares CPU DNA profiles for Illumina, ONT and HiFi
separately.

## References

No external research references were used. The algorithm is an
original implementation of seed chaining and affine-gap dynamic
programming as described above; no competing program or library was
called, linked, vendored or copied.

## Development results

Measured only on the supplied development set `../dev/mini`
(300,000 Illumina pairs, 100 bp, 17 contigs, 12,157,105 reference
bases), using:

```sh
./mapper/build.sh
time ./mapper/run.sh ../dev/mini/ref.fa ../dev/mini/manifest.tsv out.sam 8
python3 -c 'import sys; sys.path.insert(0, ".."); import score; print(score.score_run("../dev/mini", "out.sam", "../dev/mini", 0))'
```

Result: F1 0.9376, precision 0.9566, recall 0.9194, F1 at MAPQ 20
0.9478, MAPQ average precision 0.9119, fraction mapped 0.9610,
fraction of pairs ok 0.8723, oracle F1 0.9483, runtime about
11.7 seconds with 8 threads (including index build). A 2,000-pair
subset of the same data mapped in about 1.6 seconds. Single-end and
plain (uncompressed) FASTQ handling was smoke-tested by reusing the
supplied R1 file with an ONT and a HiFi manifest row; those runs
produced correctly positioned records, but no ONT or HiFi truth
scoring was available, so ONT/HiFi quality was not measured.

## Limits

ONT and HiFi placement quality and runtime on long reads were not
measured, because the supplied development set contains only
Illumina paired reads; the long-read seed sampling and banded
alignment paths are therefore unvalidated on real long-read data.
Reads shorter than 15 bp are reported unmapped. Highly repetitive
15-mers are skipped, which can reduce sensitivity in repeats.
Paired rescue only uses a uniquely mapped mate and a 3 kb window.
Performance on references much larger than the 12 Mb development
reference was not measured. MAPQ values are heuristic score
differences, not calibrated probabilities.
