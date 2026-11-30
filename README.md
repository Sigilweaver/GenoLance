# GenoLance

[![CI](https://github.com/Sigilweaver/GenoLance/actions/workflows/ci.yml/badge.svg)](https://github.com/Sigilweaver/GenoLance/actions/workflows/ci.yml)
[![License: Apache-2.0](https://img.shields.io/badge/license-Apache--2.0-blue.svg)](LICENSE)
[![Rust MSRV](https://img.shields.io/badge/rust-1.87%2B-orange.svg)](https://www.rust-lang.org)
[![Docs](https://img.shields.io/badge/docs-sigilweaver.app-blue.svg)](https://sigilweaver.app/genolance/docs/)

A fast, columnar multi-sample variant store powered by [Lance].

GenoLance ingests sample VCFs (and annotation VCFs like ClinVar) into a
LanceDB directory where every field is an Arrow column. Once ingested,
variants can be queried, joined against ClinVar, and compared across
samples entirely out of a single process - no Spark, no cloud, no
GenomicsDB.

If GenoLance is useful to you, starring the repo helps other people find it.

## Exit codes

`0` success; `1` internal, I/O or storage-engine error; `2` usage error or a
request that cannot be honoured as written (unknown sample or gene, missing
table, empty region, duplicate sample, missing store); `3` input data or stored
data rejected as malformed, truncated or inconsistent; `4` store format version
or layout not supported.

## Status

Validated against real DeepVariant WGS data (GRCh37, ~5.8M sites per
sample). It currently supports:

- `genolance ingest` - parse a VCF (plain or BGZF-compressed; BCF is not supported) and write one Arrow row per
  (sample, chrom, pos, ref, alt). Multi-allelic sites are split.
  A VCF with no sample columns and an INFO/CLNSIG header (or any file
  given `--clinvar`) goes into a separate `clinvar` table; a second
  ClinVar release needs `--replace`. Multi-sample VCFs need
  `--sample-column <name>`. A sample that is already stored needs
  `--replace`. Truncated files, malformed genotypes and mismatched
  allele counts are errors, and a failed ingest leaves no rows behind.
- `genolance query` - region queries (`--chrom --start --end`) plus
  gene lookups that resolve gene → positions via ClinVar before
  filtering the variants table.
- `genolance join` - annotate variants against ClinVar with an
  optional `--significance pathogenic`-style substring filter, an
  exact-match alternative (`--significance-exact`), quality gates
  (`--min-qual`, `--min-dp`), and gene-set restriction (`--acmg`,
  `--genes`). Chromosome naming mismatch (`chr1` vs `1`) is normalized
  automatically, so GRCh37 sample VCFs join correctly against the
  GRCh37 ClinVar build.
- `genolance compare` - `concordance`, `carrier-screen`, and
  `private` modes across two or more samples.
- `genolance screen` - combined carrier-screen + ClinVar pathogenicity
  filter: sites where *all* listed samples carry at least one ALT AND
  the site matches a ClinVar significance substring. The compound
  carrier-screening question in a single command. Supports exact
  significance matching (`--significance-exact`), quality gates
  (`--min-qual`, `--min-dp`), and gene-set restriction (`--acmg`,
  `--genes`).
- `genolance compound-het` - single-sample screen that flags genes with
  two or more heterozygous P/LP variants (possible compound het, phase
  unknown) or any homozygous P/LP variant. Same filter flags as `screen`.
- `genolance export` - reconstruct a VCF for a given sample (with
  optional region filter). **Verified byte-exact roundtrip** (modulo
  float QUAL trailing-zero formatting) on DeepVariant VCFs:
  FORMAT key order, all field values, INFO, multi-allelic grouping all
  preserved. The FORMAT and sample columns are stored as written
  (`format_keys`, `format_raw`), so the original order
  (`GT:GQ:DP:AD:VAF:PL`) and values are reproduced exactly.

## Building

This project depends on `lance-encoding`, which needs `protoc`. The easiest way to get it is through the bundled [pixi] environment:

```sh
cd GenoLance
pixi install                    # installs bcftools, samtools, libprotobuf
cargo build --release           # picks up .cargo/config.toml → $PROTOC
```

## Example

```sh
STORE=/tmp/genolance-demo
rm -rf $STORE

# Ingest two samples and a ClinVar build into one store.
# Match the ClinVar assembly to your sample VCFs (GRCh37 vs GRCh38).
genolance ingest -s $STORE --sample sampleA path/to/sampleA.vcf.gz
genolance ingest -s $STORE --sample sampleB path/to/sampleB.vcf.gz
genolance ingest -s $STORE path/to/clinvar.vcf.gz   # needs an INFO/CLNSIG header, or add --clinvar

# Region query
genolance query -s $STORE --chrom chr17 --start 43044000 --end 43125000

# Gene query (uses ClinVar position index)
genolance query -s $STORE --gene BRCA1

# ClinVar join: calls the sample carries whose significance contains "pathogenic"
# (this also matches Conflicting_classifications_of_pathogenicity). Calls with
# FILTER other than PASS are excluded and counted; --include-filtered keeps them.
genolance join -s $STORE --significance pathogenic

# Stricter: exact significance match + quality gates + ACMG SF v3 gene list
genolance join -s $STORE \
  --significance-exact "Pathogenic,Likely_pathogenic,Pathogenic/Likely_pathogenic" \
  --min-qual 20 --min-dp 10 --acmg

# Compare samples
genolance compare -s $STORE sampleA sampleB --mode concordance
genolance compare -s $STORE sampleA sampleB --mode carrier-screen

# Compound screen: sites where ALL listed samples carry a pathogenic ClinVar variant
genolance screen -s $STORE sampleA sampleB
genolance screen -s $STORE sampleA sampleB --significance "likely_pathogenic"
# Clinical-grade variant: exact P/LP match, QUAL>=20, DP>=10, ACMG genes only
genolance screen -s $STORE sampleA sampleB \
  --significance-exact "Pathogenic,Likely_pathogenic,Pathogenic/Likely_pathogenic" \
  --min-qual 20 --min-dp 10 --acmg

# Compound-het / hom-alt screen for one sample: flags genes with 2+ het P/LP
# variants (phase unknown) or any hom-alt P/LP variant. Useful for recessive disease.
genolance compound-het -s $STORE --sample sampleA \
  --significance-exact "Pathogenic,Likely_pathogenic,Pathogenic/Likely_pathogenic" \
  --min-qual 20 --min-dp 10

# Export back to VCF - verified perfect roundtrip on DeepVariant VCFs
genolance export -s $STORE --sample sampleA -o sampleA.roundtrip.vcf
genolance export -s $STORE --sample sampleA --chrom chr17 --start 43044000 --end 43125000
```

## Schema

The `variants` table:

| column        | arrow type | notes                                                  |
| ------------- | ---------- | ------------------------------------------------------ |
| `sample_name` | Utf8       | per-sample label                                       |
| `chrom`       | Utf8       | as written in the VCF (e.g. `chr1` or `1`)             |
| `pos`         | UInt64     | 1-based                                                |
| `ids`         | Utf8       | VCF ID column (`;`-joined), nullable                   |
| `ref_allele`  | Utf8       |                                                        |
| `alt_allele`  | Utf8       | one row per ALT                                        |
| `alt_index`   | UInt32     | 0-based position in the original ALT list              |
| `alt_count`   | UInt32     | total ALTs at this site                                |
| `quality`     | Float32    | QUAL                                                   |
| `filter`      | Utf8       | `;`-joined FILTER field                                |
| `genotype`    | Utf8       | per-ALT encoded GT (`0/1`, `1/1`, `./.`, ...)            |
| `gt_raw`      | Utf8       | original un-split GT (`1/2`, `0\|1`, ...)                |
| `read_depth`  | UInt32     | FORMAT/DP                                              |
| `format_ad`   | Utf8       | FORMAT/AD, comma-joined ("10,5")                       |
| `format_gq`   | UInt32     | FORMAT/GQ                                              |
| `format_pl`   | Utf8       | FORMAT/PL, comma-joined                                |
| `allele_freq` | Float32    | INFO/AF for this ALT (if present)                      |
| `format_keys` | Utf8       | the FORMAT column as written (`GT:GQ:DP:AD`); a lone `.` is stored as NULL |
| `format_raw`  | Utf8       | the sample column exactly as written (`0/1:35:10:5,5`) |
| `info_raw`    | Utf8       | the INFO column exactly as written; duplicated across ALTs |
| `source_ordinal` | UInt64  | 0-based index of the source record in its file; rows of one record share it |
| `norm_pos`, `norm_ref`, `norm_alt` | UInt64, Utf8, Utf8 | upper-cased, trimmed (`bcftools norm` style, not left-aligned) form used to join against ClinVar |

The `clinvar` table adds `variation_id`, `gene_symbol` (first gene),
`gene_symbols` (list of every gene of GENEINFO), `clinical_significance`,
`review_status`, `disease_name` and the same `norm_*` columns.

The `samples` table (registry, one row per ingested sample) stores
`sample_name`, `source_path`, `vcf_header` (header text), `ingested_at`,
`reference`, `contigs` (contig lengths), `assembly` and `ingest_complete`. It
backs `genolance export`'s header reconstruction. The `store_meta` table holds
the store `format_version` and the ClinVar release (`clinvar_release`,
`clinvar_source`, `clinvar_assembly`, `clinvar_reference`, `clinvar_contigs`).

**Format version.** A store records `MAJOR.MINOR` (currently 1.0). Another
major is refused: a newer one asks for a newer genolance, an older one (and
every store written before versions existed) cannot be upgraded in place and
must be rebuilt by ingesting the VCFs and the ClinVar release into a new store
directory. The same major opens at any minor; a newer minor is read-only. A new
minor only adds nullable columns and metadata keys, and a command that needs a
column an older store lacks stops with an error naming the table and column.
Changing or removing a column, or what a value means, is a new major. A sample
whose ingest was interrupted is refused by every command until it is
re-ingested with `--replace`.

**Alleles.** `join` and the other ClinVar commands match on an upper-cased,
trimmed (parsimonious) form of REF/ALT, not a left-aligned one. Normalise
inputs with `bcftools norm -f <reference.fa>` first, so a deletion in a repeat
is written the way ClinVar writes it; symbolic, breakend and `*` alleles are
stored but only join records that write them identically.

**Assembly.** Each sample's and the ClinVar release's assembly (GRCh37, GRCh38,
T2T-CHM13) is recorded at ingest, from contig lengths and the `##reference`
line, or declared with `--assembly`. ClinVar files from NCBI have
`##reference=GRCh38` and no `##contig` lines.

## Known limitations

- Ingest is single-threaded per file; parallelism is on the CLI
  `files` list. For 100+ samples this will be the first thing to
  optimize.
- `--gene` matches any gene symbol of a ClinVar `GENEINFO` record, exactly
  (case-sensitive).
- `join`, `screen`, `compound-het` and `pgx` compare contig lengths in the
  sample and ClinVar headers and stop on a mismatch (or when no contig can be
  compared); `--skip-reference-check` turns that off.
- Per-ALT split genotype (`genotype` column) is lossy for >2-allele
  sites; use `gt_raw` for the original call.
- Chromosome naming (`chr1` vs `1`) is normalized in join/query/screen,
  so a store with `chr`-prefixed variants joins correctly against a
  ClinVar build that uses bare chromosome names (e.g. GRCh37). No
  rewriting on ingest.
- **`genolance export` is verified-lossless on DeepVariant VCFs**:
  all 10,000-site stress tests produce zero diffs (after float
  QUAL normalization). The FORMAT and sample columns are stored as written
  and reproduced exactly. The only intentional semantic difference: QUAL `52.10` is
  emitted as `52.1` (equivalent float, `bcftools`-transparent).
- Scalar indices are **not** built automatically - run
  `genolance index -s $STORE` once after ingest to create BTree
  indices on `pos` and Bitmap indices on `chrom`, `sample_name`,
  `gene_symbol`, and `clinical_significance`. Safe to re-run after
  further ingests to refresh. Gene queries go from ~5s to sub-second
  on the fixture data once indexed.

[Lance]: https://lancedb.github.io/lance/
[pixi]: https://pixi.sh
