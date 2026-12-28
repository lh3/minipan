## <a name="started"></a>Getting Started

```sh
# Build minipan
git clone https://github.com/lh3/minipan.git
cd minipan
curl -L https://github.com/meta/zstd/releases/download/v1.6.0/zstd-1.6.0.tar.gz|tar zxf -
(cd zstd-1.6.0 && make)             # build zstd
make zstd=zstd-1.6.0

# Download the human579 index (7.3GB)
wget https://openhgl.s3.us-east-1.amazonaws.com/human/human579/human579.mpz

# Extract from human579
./minipan stat human579.mpz > human579.mpz.stat   # list contigs
./minipan e human579.mpz HG002#1#chr11:10,000,001-20,000,000 > out.fa

# Find long-read chains (no base alignment)
./minipan mapidx -t4 human579.mpz   # build mapping index
./minipan map -t4 human579.mpz.mpm hifi.fa > out.paf
```

## Table of Contents

- [Getting Started](#started)
- [Introduction](#intro)
- [Users' Guide](#uguide)
  - [Installation](#install)
  - [Compressing a pangenome](#compress)
  - [Extracting subsequences](#extract)
  - [Finding approximate matches against a pangenome](#map)
  - [Comparison to AGC and LCG](#comp)
    - [Comparison to LCG](#comp-lcg)
    - [Comparison to AGC](#comp-agc)
- [Use of AI](#ai)
- [Limitations](#limit)

## <a name="intro"></a>Introduction

Minipan compresses *similar* genomes in a pangenome and finds long sequence
matches against them. It extends [Diego Diaz][dd]'s work on locally consistent
grammar ([LCG][lcg]) with strand-symmetric LCG and LCG-based chaining. Minipan
can compress [579 human genomes][openhgl] to 7.3GB (versus 3.7GB with
[AGC3][agc]) and find long chains for HiFi reads, without base alignment, at a
speed comparable to [minibwa][mb] with alignment.

Minipan is a *proof-of-concept* project. The output formats may change and more
functionality may be added in future.

## <a name="uguide"></a>Users' Guide

### <a name="install"></a>Installation

Minipan depends on the [zstd][zstd] compression library. If you have zstd
installed on the system path, type `make` to compile. If not, download and
compile zstd first as follows:
```sh
cd minipan
curl -L https://github.com/meta/zstd/releases/download/v1.6.0/zstd-1.6.0.tar.gz|tar zxf -
(cd zstd-1.6.0 && make)             # build zstd
make zstd=zstd-1.6.0
```

It is worth noting that on 16 CPU threads, minipan compression is about twice
as fast as gzip decompression with the official [zlib][zlib]. To remove this
performance bottleneck, it comes with the vibe-coded [minigz][minigz] library
that is a few times faster than the official zlib.

### <a name="compress"></a>Compressing a pangenome

To compress multiple similar genomes (`-o` is required):
```sh
minipan build -t16 -o archive.mpz *.fa.gz
```
This command line can compress 579 human genomes in less than 2.5 hours.
We can append new genomes to an existing archive:
```sh
minipan build -i old.mpz -t16 -o new.mpz *.fa.gz
```
or merge two existing achieves:
```sh
minipan merge -o new.mpz -t16 old1.mpz old2.mpz
```
*Importantly*, merging is done in the compressed space. Merging two archives
with each containing hundreds of human genomes can be achieved in minutes
rather than hours. The output binary remains the same as long as the input
sequence order is the same, i.e., minipan archives are reproducible.

Minipan outputs zstd-compressed grammar, aka zgram, by default. The raw grammar
without compression is more than twice as large but is faster to load.
We can convert the two formats with:
```sh
minipan convert -o archive.mpr -Or archive.mpz
minipan convert -o archive.mpz -Oz archive.mpr
```

### <a name="extract"></a>Extracting subsequences

We can find the sequence names in a minipan archive with
```sh
minipan stat archive.mpz > archive.stat
```
or extract subsequences with
```sh
minipan e human579.mpz HG002#1#chr11:10,000,001-20,000,000
```

### <a name="map"></a>Finding approximate matches against a pangenome

Construct a mapping index first:
```sh
minipan mapidx -t8 archive.mpz
```
This generates an `archive.mpz.mpm` file and takes a few minutes given 579
human genomes. Then map a FASTA/Q file against the generated index:
```sh
minipan map -t8 archive.mpz.mpm reads.fq.gz > aln.paf
```
Minipan generates a [PAF][paf] file without base alignment. It does not
compute number of matching bases and alignment block length; it sets mapping
quality to 0 as mapping quality is expected to be small against a pangenome.

### <a name="comp"></a>Comparison to AGC and LCG

[AGC][agc] and [LCG][lcg] are compression tools. They do not support
approximate string matching. They cannot merge two archives, either.

#### <a name="comp-lcg"></a>Comparison to LCG

Minipan is *heavily* influenced by LCG. The basic grammar algorithm and data
structure are learned from LCG. Minipan adds strand-specific grammar for
nucleotide strings. This helps to reduce the number of phrases on opposite
strands and it also greatly simplifies string matching. Minipan output is
reproducible. In terms of archive sizes, minipan produces smaller
zstd-compressed grammar but larger raw grammar due to the lack of grammar
simplification in LCG.

#### <a name="comp-agc"></a>Comparison to AGC

For near complete human genomes, AGC produces smaller archives. The LCG
benchmark seems to suggest that AGC is less effective given fragmented contigs.
Due to distinct data structures, sequence retrieval speed probably differs
between AGC and minipan. I have not evaluated that.

## <a name="ai"></a>Use of AI

Claude Fable and Gemini Neon have played a critical role in the development of
minipan. They suggested or implemented several key features in minipan
including strand-symmetric grammar (first by Neon), reproducible archive
(improved by Fable), zstd compression (Neon better than Fable), mapping index
(Neon better) and the chaining algorithm (Neon). I still lead the design and
write the majority of the core algorithm. Commits primarily contributed by AI
are tagged with a `Co-Authored-By` line in commit messages.

## <a name="limit"></a>Limitations

To name a few (among many):

* Low compression ratio for non-repetitive string collections
* No easy to retrieve an entire genome
* Not supporting memory-mapped files
* No base alignment
* Not properly handling recombinations during mapping

[dd]: https://github.com/ddiazdom
[lcg]: https://github.com/ddiazdom/lcg
[openhgl]: https://github.com/lh3/OpenHGL
[agc]: https://github.com/refresh-bio/agc
[mb]: https://github.com/lh3/minibwa
[zstd]: https://github.com/meta/zstd
[minigz]: https://github.com/lh3/minigz
[zlib]: https://zlib.net/
[paf]: https://github.com/lh3/miniasm/blob/master/PAF.md
