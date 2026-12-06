# PASA-XG status

Last updated 2026-10-25 (overnight build).

## Working

| Stage | What | Checked by |
|---|---|---|
| prep | genome faidx + minimap2 index; annotation (GTF/GFF3) parsed and CDS-checked | unit tests; sample data (281 genes, 2 with CDS problems) |
| align | minimap2 per `--input_type`, or a given BAM | sample data |
| assemble | LRAA v0.51.1 (`scripts/lraa_image.sh`; paper runs: `pasa_mode_v2` checkout via `scripts/lraa_dev.sh`), ref-guided with an annotation | sample data |
| isoforms | LRAA GTF + expression into one table, isoform FASTA | sample data |
| coding | TransDecoder LongOrfs/Predict (`-S`, single best), ORFs mapped to the genome | all 785 genome-mapped proteins equal TransDecoder's |
| annot_update | PASA's comparer/updater over LRAA isoforms, multi-round | unit tests per decision type; sample data vs Perl PASA (below) |
| gene_models | coding models straight from the isoforms | sample data |
| report | deliverables in `outputs/`, `summary.tsv` | sample data |

Resume: each stage's checkpoint is keyed on its inputs' content, its settings and its
own source code; a rerun stage starts from an empty directory (TransDecoder and LRAA keep
their own checkpoints, which would otherwise serve stale results).

## Sample data (PASApipeline sample_data, transcripts, orig_annotations_sample.gff3)

Whole pipeline: about 2.5 minutes on 4 CPUs (LRAA ~70 s, TransDecoder ~10-90 s).

Annotation update rounds: round 1 evaluates 1006 isoforms and incorporates 602;
round 2 revisits 148 and incorporates 21; round 3 revisits 7 and adds nothing.

Round 1 against Perl PASA's round 1 (same reads, minimap2; Perl uses its own assembler):

| | Perl | PASA-XG |
|---|---|---|
| genes after update | 456 | 440 |
| original genes changed | 131 | 138 (118 in common) |
| isoforms added to original genes | 29 genes | 51 genes |
| new or changed structures (introns + CDS) | 375 | 375 (245 identical) |
| novel genes | 179 | 161 (121 overlap a Perl novel gene) |

Final annotations (PASA-XG after 3 rounds vs Perl after its 2 rounds, as in PASA's
sample pipeline): genes 439 vs 456; original genes changed 139 vs 131 (118 in common);
new or changed structures 375 vs 378 (246 identical). Perl's second round mostly
re-confirms its first (3 new structures); PASA-XG's round 2 incorporates 21 more.

Disagreements inspected so far follow from different assemblies (LRAA vs PASA's
assembler) feeding the same validation rules, not from a rule difference.

Perl reference run: `PASA_port/perl_ref_annot/run_annot.sh` (needed DB_File and FASTA36
added to `tools/perl_env`).

## PacBio test (LRAA testing/single_contig: 2,507 reads, GENCODE subset of 50 genes)

`--bam` input, `--input_type pacbio_hifi`: 115 isoforms; round 1 incorporates 69
(36 protein updates, 14 new isoforms, 13 matches, 6 UTR updates), round 2 none.
This run exposed 5'-incomplete reference CDSs (GENCODE `cds_start_NF`) being translated
from the wrong frame; the first CDS phase is now honored everywhere (0 of 336 reference
CDSs flagged, was 89).

## TSS / polyA-aware update (2026-11-02, docs/TSS_POLYA_DESIGN.md)

Sites are LRAA's TSS/PolyA calls (also the tags on `--isoforms_gtf`) plus `--tss_sites` /
`--polya_sites` BEDs, within `--site_window` 50 bp. The rules:
- An anchored model end doesn't move. A model end is anchored if a site is nearby, and every end
  is anchored under `--additive`; an end with no UTR is never anchored.
- A supported isoform end extends an unanchored model end, the most-expressed isoform first.
- Models are never shortened.
- `--alt_end_isoforms protein` (the default): an isoform that differs from a model only at its
  ends is added only when its protein differs. Its supported ends are recorded on the model as
  `alt_tss_sites` / `alt_polya_sites`.
- Every transcript gets `tss_support` / `polya_support`.

**chr22 E0 benchmark** (PBMC PacBio, GENCODE 47 truth):
- Recovery of deleted genes, UTRs, split genes and alternative isoforms is unchanged.
- Changed models whose intron chain is in GENCODE have their 5' end within 50 bp of GENCODE's
  73% of the time, against 70% before; 3' ends are unchanged.
- The alternative-end rule removes about 110 same-protein end variants from the added
  structures (706 to 597 in default mode). About 90 of those match a GENCODE transcript. This is
  the cost of the user's rule; `--alt_end_isoforms all` restores them (704).

**E5 chr22 pilot** (101-sample Isopedia merge into GENCODE v50, `--additive`, CAGE + PolyASite):

| | transcripts added | added with 5' end at a site | added with 3' end at a site |
|---|---|---|---|
| `--alt_end_isoforms all` | 6,853 | 86% | 87% |
| `--alt_end_isoforms protein` | 4,218 | 84% | 86% |
| (GENCODE v50's own 15,002) | | 60% | 66% |

With `protein`, 3,006 same-protein end variants were recorded on their models instead of added
(1,326 models carry `alt_tss_sites`, 1,198 `alt_polya_sites`).

## Coding regions: pytransdecoder (2026-11-02)

The coding stage runs pytransdecoder 0.2.1 (PyPI) instead of Perl TransDecoder 5.7.1, same options.
- E5 pilot, 2,950 isoforms whose intron chain matches a complete GENCODE v50 coding transcript: the ORF
  reproduces GENCODE's CDS exactly for 86.7% (Perl: 66.7%). Most of the gain is Perl's 5'-partial calls
  that are complete in GENCODE (624 to 102); pytransdecoder finds no ORF slightly more often (176 vs 130).
- chr22 E0 benchmark (alignment and assembly cached, default mode): deleted genes recovered 21 vs 17;
  added or changed multi-exon structures found in GENCODE 284 vs 267; every other measure equal or within 1.

## Not done yet

- Alternative splicing (waiting on the user's Python code and alt TSS/polyA work).
- Docker image and WDL: drafts in `docker/` and `WDL/`, not built or run.
- Release on PyPI and/or bioconda (`pasa-xg`). Requested by the user 2026-11-02. External
  tools (minimap2, LRAA, TransDecoder, samtools) make bioconda the natural home for a full
  install; PyPI would carry the Python package alone.
- TSS and PolyA site awareness in the annotation update (user, 2026-11-02). Sites come from two
  sources: LRAA's own TSS/PolyA calls on its isoforms, and known sites supplied by the user
  (e.g. CAGE peaks, PolyASite / PolyA_DB). Today the isoform table carries LRAA's TSS/PolyA flags
  (`isoforms.py`, also read from `--isoforms_gtf`) but `annot_update` ignores them: UTR
  extensions and end changes follow PASA's rules alone.
- Borrow LRAA's merge rules for the update-vs-new-isoform decision (user, 2026-11-02). When an
  isoform matches an existing model except at its ends, decide whether to update that model or
  add a separate isoform the way LRAA's merge does (`merge_LRAA_GTFs.py`, Splice_graph): a
  supported TSS/PolyA that differs keeps its own isoform, an unsupported end is absorbed into the
  compatible model. Ties in with the item above.
- Benchmarks (human with PacBio/ONT, Arabidopsis, Trinity).
- Repo not yet on GitHub (`PASApipeline/PASA-XG` to be created).

## Recovery benchmark: human chr22, PacBio Kinnex PBMC reads (2026-10-26)

Truth: GENCODE47 chr22 protein-coding genes (428). Degraded input (scripts/bench_degrade.py,
seed 1): canonical transcript only; 48 genes deleted, 87 cut back to their CDS, 21 split
in two. Scored by scripts/bench_score.py ("supported" = an LRAA isoform has the truth
structure, i.e. what the evidence allows). Data under bench/ (not in git).

Whole chr22 (1.29M reads, `--bam`, 8 CPUs): 29 min, 1.35 GB peak; LRAA is 27 of the 29 min.

| | PASA behavior (`--replace_supported_models`) | default | default + `--min_fl_orf_aa 100` |
|---|---|---|---|
| deleted genes recovered (25 supported) | 21 | 21 | 25 |
| UTR-trimmed models regaining UTR (41 supported) | 45 | 44 | 48 |
| split genes rejoined with truth structure (8 supported) | 7 | 8 | 9 |
| alternative isoforms restored (277 supported) | 96 | 102 | 110 |
| correct canonical models changed (of 272) | 97 | 13 | 29 |
| added multi-exon structures found in GENCODE | 42% | 34% | 31% |

Region chr22:42-45 Mb (83,553 reads, same reads as FASTA for both pipelines):

| | Perl PASA | Perl, MIN_FL_ORF_SIZE=100 | PASA-XG | PASA-XG, --min_fl_orf_aa 100 |
|---|---|---|---|---|
| wall time / peak memory | 77 min / 4.3 GB | | 6 min / 1.4 GB | |
| deleted genes recovered (3 supported) | 0 | 0 | 2 | 3 |
| UTR-trimmed models regaining UTR (4 supported) | 0 | 0 | 4 | 4 |
| alternative isoforms restored (16 supported) | 1 | 4 | 5 | 5 |
| added multi-exon structures (in GENCODE) | 1 (0) | 27 (4) | 60 (13) | 86 (17) |

Perl PASA (all reads marked full-length) chains long reads into very large assemblies
(up to 839 kb) and rejects 820 of 899 for low coding fraction; PASA's assembler is not
built for long reads, which is the case for PASA-XG.

Fixes found by the benchmark: TransDecoder 5'-partial ORFs on full-length isoforms (now
started at the first in-frame ATG); supported reference models no longer replaced
(`--replace_supported_models` restores PASA's behavior).

### Revision (2026-10-26): TransDecoder's ORF calls, NMD rule, TRUST_FL_STATUS

- TransDecoder decides complete vs partial; the first-ATG override is gone, so a
  5'-partial ORF takes PASA's non-FL (EST) path.
- `REJECT_NMD_TARGETS` (default on): no update may produce a model whose stop codon lies
  more than 50 nt upstream of its last exon-exon junction.
- `TRUST_FL_STATUS` (PASA's `--TRUST_FL_STATUS`, default on): a compatible FL isoform
  that the model extends past stays FL. PASA otherwise treats it as an EST, so it no
  longer shields the model from replacement (status 8); with LRAA's trimmed ends that
  was the cause of most damaged models (58 of 91 cases; 21 more: supporter < 40% coding).
- Percent coding (CDS / transcript), chr22: GENCODE canonical 32% below 40% (11% below
  20%); LRAA complete-ORF isoforms 41% below 40% (10% below 20%); NMD-biotype 69% below 40%.

chr22 recovery (same LRAA assembly for all; "of" = supported by the reads):

| | PASA rules | p40, PASA rules, no refine | p40 +NMD +trust_FL | same, no protection | p30 | p20 | p0 | of |
|---|---|---|---|---|---|---|---|---|
| deleted genes recovered | 21 | 16 | 17 | 16 | 19 | 21 | 21 | 25 |
| UTRs restored | 45 | 46 | 45 | 46 | 45 | 47 | 47 | 41 |
| split genes rejoined (true chain) | 7 | 9 | 10 | 9 | 11 | 11 | 11 | 8 |
| alt isoforms restored | 96 | 106 | 107 | 102 | 112 | 113 | 114 | 277 |
| correct models, chain changed (of 272) | 97 | 82 | 8 | 38 | 11 | 11 | 11 | |
| added/changed multi-exon (in GENCODE) | 742 (309) | 754 (284) | 687 (267) | 673 (270) | 762 (296) | 816 (314) | 851 (324) | |

p30/p20/p0 columns: NMD + trust_FL + protection on. ("PASA rules" = the earlier run with
first-ATG starts.)

### Perl PASA on LRAA's isoforms (2026-10-26)

Perl PASA given LRAA's 4,620 chr22 isoforms as transcripts (minimap2, `-I 100000`,
FL = complete TransDecoder ORF via `-f`, default compare settings, 3 rounds), against
PASA-XG on the same isoforms:

| | Perl PASA | Perl, `--stringent_alignment_overlap 30` | PASA-XG, PASA rules | PASA-XG defaults | of |
|---|---|---|---|---|---|
| deleted genes recovered | 16 | 16 | 16 | 17 | 25 |
| UTRs restored | 47 | 49 | 46 | 45 | 41 |
| split genes rejoined (true chain) | 9 | 9 | 9 | 10 | 8 |
| alt isoforms restored | 95 | 99 | 106 | 107 | 277 |
| correct models, chain changed (of 272) | 72 | 74 | 82 | 8 | |
| added/changed multi-exon (in GENCODE) | 627 (194) | 639 (201) | 754 (284) | 687 (267) | |

Perl's assembler re-merges the isoforms (4,620 in, 3,690 assemblies), which costs alt
isoforms; the update rules agree closely. Run time ~2 h per Perl run (4 CPUs) vs ~1 min
for PASA-XG's update stage.

Raw reads as Perl input (chr22:42-45 Mb, 83,553 reads all flagged FL) restore almost
nothing. Launch_PASA_pipeline.pl's 500 kb max intron admitted ~99 spurious 200-470 kb
introns; with 100 kb, readthrough reads still chain neighbours (19 reads join PARVB
and PARVG into one 630-read assembly), and the 40% coding check rejects most assemblies.
