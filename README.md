# Nucleaze 🧬

[![Rust tests](https://github.com/securebio/nucleaze/actions/workflows/rust.yml/badge.svg)](https://github.com/securebio/nucleaze/actions/workflows/rust.yml)
[![License: MIT](https://img.shields.io/badge/license-MIT-yellow.svg)](LICENSE)

Nucleaze filters FASTA or FASTQ reads against reference sequences. It breaks
each reference into short sequences called *k-mers*, then checks read windows
against that index. By default, one matching window is enough to keep a read.
Paired reads stay together.

## Install

To install this checkout on Linux or macOS, first install a current stable
[Rust toolchain](https://rustup.rs/). From the repository root, run

```bash
cargo install --path . --locked
nucleaze --version
```

For a local build without installing, use `cargo build --release --locked`.
The executable is `target/release/nucleaze`. Run `nucleaze --help` for all options.

## Filter reads

```bash
nucleaze --ref refs.fa --in reads.fq --k 21 --canonical \
  --outm matched.fq --outu unmatched.fq
```

This builds a nucleotide index from `refs.fa` and writes two files.
`matched.fq` contains reads with at least one matching 21-mer.
`unmatched.fq` contains the rest. The default k is 21.
`--canonical` lets a nucleotide window match either strand.

- Omit `--in` or use `--in -` to read from standard input.
- Omit an output option to skip that file. Omit both outputs for counts only.
- Use `.fa`, `.fna` or `.fasta` for FASTA output. Other extensions select FASTQ.
  Use a file path for sequence data. `stdout.fa` and `stdout.fq` share standard
  output with run messages.
- Add `--order` to preserve input order within each output file. Otherwise
  parallel chunks can finish in a different order.

### Paired reads

Pass the two mate files in the same order. For interleaved input, use
`--in pairs.fq --interinput` in place of `--in R1.fq --in2 R2.fq`.

```bash
nucleaze --ref refs.fa --in R1.fq --in2 R2.fq --minhits 3 --pairhits \
  --outm matched_R1.fq --outm2 matched_R2.fq \
  --outu unmatched_R1.fq --outu2 unmatched_R2.fq
```

By default, either mate must reach `--minhits` on its own. With `--pairhits`,
Nucleaze adds hits across mates. In this example, two hits on one read and
one on the other pass the pair. Overlapping matching windows count separately.
In exact mode, a threshold of zero means one hit.

For interleaved output, omit both `--outm2` and `--outu2`. To split output
from two input files, supply both second-mate options as shown above.

## Saved index files

Use `--saveref` to **write** an index and `--binref` to **load** it.

```bash
# Build the index while screening the first reads.
nucleaze --ref refs.fa --canonical --saveref refs.bin --in reads.fq --outm first.fq

# Check the settings, then reuse the index.
nucleaze --indexinfo refs.bin
nucleaze --binref refs.bin --in more.fq --outm second.fq
```

A new exact index records the Nucleaze version, alphabet, k, strand setting,
reference name, k-mer count and filters. For example, the first lines of
`--indexinfo refs.bin` for the index above are

```text
nucleaze_version=1.6.0
alphabet=nt
k=21
canonical=true
```

The header supplies the index settings automatically. Choose the hit threshold
each time you screen reads. Nucleaze uses a saved canonical index on both
strands. To change a noncanonical index to canonical, rebuild it from the
reference.

If you supply both `--binref` and `--ref`, Nucleaze can rebuild an incompatible
primary index. Use `--saveref` to save the rebuilt index. To force a fresh
build after changing reference sequences, omit `--binref`.

### Older indexes

For an exact index without a header, supply its original `--k`, `--alphabet`
and strand setting. Nucleaze cannot verify the old strand setting or recover
the filter history. Use `--saveref` with a new path to add a header. Legacy
noncanonical nucleotide indexes with k = 32 need a fresh build from the reference.

Keep an older copy if you still use a release that cannot read headers.
Bloom indexes use a separate `.nkb` format.

## Choose an alphabet

Exact matching is the default. The alphabet determines what one letter of
a k-mer represents. Set `--k` explicitly when the maximum is below 21.

| `--alphabet` | What one letter represents | Maximum k |
|---|---|---:|
| `nt` (default) | One nucleotide | 32 |
| `wobble` | Two consecutive bases, skipping every third base | 16 |
| `aa20` | One amino acid | 12 |
| `murphy10` | One of 10 amino acid groups | 16 |
| `dayhoff6` | One of 6 amino acid groups | 21 |

Wobble uses the same pattern on both strands. At `--k 12` it compares
24 bases over a span of 35. Changes at skipped positions do not affect the match.

For amino acid alphabets, Nucleaze translates the reference and reads in
all six reading frames. A stop codon normally breaks a k-mer.
`aa20-stop`, `murphy10-stop` and `dayhoff6-stop` treat TAA, TAG and TGA as
one extra letter so a match can span a stop. The maximum k stays the same.
Ambiguous bases still interrupt translation.

## Screening with two indexes

A read or pair passes if **either index** reaches its own threshold.
The two indexes count hits independently. The second index must be a saved
exact index. These settings illustrate the rule.

```bash
nucleaze --ref refs.fa --in reads.fq --alphabet wobble --k 12 \
  --mindistinct 6 --saveref wobble.bin
nucleaze --ref refs.fa --in reads.fq --alphabet murphy10 --k 13 \
  --minentropy 2 --saveref murphy.bin

nucleaze --in R1.fq --in2 R2.fq --outm matched.fq --outu unmatched.fq \
  --binref wobble.bin --binref2 murphy.bin --minhits2 3 --pairhits2
```

Here a pair passes with one wobble hit on either mate or three Murphy-10
hits across both mates. The output files contain interleaved pairs.

| Setting | Primary index | Second index |
|---|---|---|
| Saved file | `--binref` | `--binref2` |
| Letter count | `--k` | `--k2` |
| Alphabet | `--alphabet` | `--alphabet2` |
| Minimum hits (default 1) | `--minhits` | `--minhits2` |
| Sum across mates | `--pairhits` | `--pairhits2` |

If the second index has no header, specify `--k2` and its original alphabet
(`--alphabet2` defaults to `nt`). It uses the command line's `--canonical`
setting. A mismatch with a second index header is an error. Rebuild that
index separately. To screen with more indexes, pass the unmatched reads to
another run. Remember `--interinput` for interleaved pairs.

## Filter the index

These options apply to the primary exact index. Filter a second index when
building it.

- `--mindistinct` sets the minimum number of different letters in each k-mer.
- `--minentropy` sets the minimum Shannon entropy in bits. It also accounts
  for how evenly the letters occur. A repeated single letter has zero entropy.
- `--subtract` removes k-mers listed in a file produced by `--sharedout`.

For example, to remove k-mers shared with another reference, first write
the shared list. That step exits without reading input reads.

```bash
nucleaze --binref wobble.bin --sharedwith host.fa --sharedout shared.bin
nucleaze --binref wobble.bin --subtract shared.bin --saveref wobble-nohost.bin \
  --in reads.fq --outm filtered.fq
```

**Build a separate shared list for each k, alphabet and strand setting.**
The list contains only little-endian 64-bit values. It cannot warn you about
a mismatch. For example, a list made with `murphy10` omits the stop-containing
k-mers of `murphy10-stop`.

Filters accumulate when you load an index. To restore removed k-mers, start
from the original index or reference. Nucleaze saves a loaded exact index again
only if it changed or you are adding a header to an older file at a new path.

## Inspect matches

Use `--profile hits.tsv` to record every matching window, including hits on
reads below the threshold. Profiling scans each read in full. It works with
one index at a time.

Use `--ref refs.fa --seqidmap map.bin` to map each reference k-mer to the
**first** sequence containing it. Shared k-mers can occur in other sequences
too. The map contains 12-byte little-endian records (a 64-bit k-mer and a
32-bit sequence number). `map.bin.names.tsv` links zero-based numbers to
sequence IDs. This mode reads the reference directly and exits.

### Profile TSV format

The file starts with a `#nucleaze-profile` metadata line and a column header. A completed file ends with `#total_reads` and the number of reads examined, including reads with no hits and a trailing unpaired read in interleaved input.

| Column | Value |
|---|---|
| `read_idx` | Zero-based input position. For separate paired input files, reads are numbered in mate order, alternating between the two files. |
| `mate` | `0` for single-end input, `1` or `2` for paired input. |
| `read_id` | The first whitespace-delimited token of the input record ID. |
| `read_len`, `windows` | Read length in bases and number of valid windows examined, respectively. |
| `pos` | Comma-separated zero-based starts of hit windows, measured from the left end of the original read on either strand. |
| `frame` | Comma-separated frames for translated alphabets (`0`–`2` forward, `3`–`5` reverse) and `0` for each wobble hit. The nucleotide profile omits this column. |
| `kmer` | Comma-separated hexadecimal values. Entries correspond to the same entries in `pos` and, when present, `frame`. |

Parallel chunks can appear out of input order. Use `--order` to emit them in input order. Profiling stores each in-flight chunk's formatted TSV in memory alongside its read data. Memory grows with the number of hits, and `--order` can retain later chunks while it waits for an earlier one. Under `--maxmem`, allow room for these buffers in addition to the index and read data.

## Memory and performance

- `--threads` limits worker threads. The default uses all available threads.
- `--maxmem 5G` requests a process address space limit. You can also use
  megabytes, for example `--maxmem 500M`. Leave room for buffers and the index.
- When memory allows and `--maxmem` is unset, an exact index with at least
  1,048,576 k-mers can use a lookup filter. It costs about 1–2 extra bytes
  per k-mer. Nucleaze still verifies hits against the exact index. The filter
  is rebuilt in memory and does not change the saved file.
- For approximate nucleotide matching, `--fpr 0.01` requests a Bloom filter
  with a target false-positive rate of 1% for a 150-base read. Actual rates
  depend on the input. Bloom mode uses less memory and can report false
  matches. It does not support index filters, paired hit summation or a
  second index. Omit `--fpr` or set it to zero for exact matching.

## Credits and license

Nucleaze was inspired by [BBDuk](https://archive.jgi.doe.gov/data-and-tools/software-tools/bbtools/bb-tools-user-guide/bbduk-guide/)
by Brian Bushnell. See the [original Rust forum post](https://users.rust-lang.org/t/introducing-nucleaze-fast-multi-threaded-k-mer-sequence-filtration/138630)
for background.

[Report an issue](https://github.com/securebio/nucleaze/issues) · [MIT license](LICENSE)
