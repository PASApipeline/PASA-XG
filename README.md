# PASA-XG

Transcript-evidence genome annotation across sequencing generations: ESTs and
cDNAs, short-read assemblies (Trinity, StringTie) and PacBio/ONT long reads.
A rebuild of the [PASA](https://github.com/PASApipeline/PASApipeline) pipeline:
minimap2 aligns, [LRAA](https://github.com/MethodsDev/LongReadAlignmentAssembler)
assembles and quantifies isoforms, [pytransdecoder](https://pypi.org/project/pytransdecoder/) finds coding regions, and PASA's
annotation comparison and update logic runs on the result.

Status: early development. See [DESIGN.md](DESIGN.md) and [STATUS.md](STATUS.md).

## Quick start

```bash
pip install -e .            # installs pytransdecoder; plus minimap2, samtools, LRAA on PATH
pasa-xg run --genome genome.fa --reads reads.fq.gz --input_type pacbio_hifi \
    --annotation annot.gff3 --cpu 16 --out run/
pasa-xg status --out run/
```

`--input_type` is `pacbio_hifi`, `ont` or `transcripts`; `--bam` replaces `--reads`
to start from alignments. A stopped run resumes where it left off; `--from <stage>`
reruns a stage and everything after it.

## Development

- LRAA: v0.51.1 or later (`--pasa_mode` and `--preassembled_input` are in the release).
  `scripts/lraa_image.sh` runs the LRAA in a released `lraa-core` image (`$LRAA_SIF`,
  default v0.51.1); point `$PASA_XG_LRAA` or `--lraa_cmd` at it.
  `scripts/lraa_dev.sh` runs the October `pasa_mode_v2` checkout (v0.45.1 + fix 0b07fdc)
  that the paper experiments used.
- Tests: `pytest tests`.
