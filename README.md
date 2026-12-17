# PASA-XG

Transcript-evidence genome annotation across sequencing generations: ESTs and
cDNAs, short-read assemblies (Trinity, StringTie) and PacBio/ONT long reads.
A rebuild of the [PASA](https://github.com/PASApipeline/PASApipeline) pipeline:
minimap2 aligns, [LRAA](https://github.com/MethodsDev/LongReadAlignmentAssembler)
assembles and quantifies isoforms, [pytransdecoder](https://pypi.org/project/pytransdecoder/) finds coding regions, and PASA's
annotation comparison and update logic runs on the result.

**Documentation: the [PASA-XG wiki](https://github.com/PASApipeline/PASA-XG/wiki)**
([installation](https://github.com/PASApipeline/PASA-XG/wiki/Installation),
[quick start](https://github.com/PASApipeline/PASA-XG/wiki/Quick-Start),
[all options](https://github.com/PASApipeline/PASA-XG/wiki/Options)).
The wiki is also in this repository as the `wiki/` submodule
(`git clone --recurse-submodules`, or `git submodule update --init wiki`).

Status: in active development (0.1.0.dev0); options and outputs may still change.

## Quick start

```bash
pip install .     # plus minimap2, samtools and LRAA >= v0.51.1 (see the wiki)
pasa-xg run --genome genome.fa --reads reads.fq.gz --input_type pacbio_hifi \
    --annotation annot.gff3 --cpu 16 --out run/
pasa-xg status --out run/
```

## Development

- Design notes: [DESIGN.md](DESIGN.md), [STATUS.md](STATUS.md), [docs/](docs/).
- Tests: `pytest tests`.
- LRAA: `scripts/lraa_image.sh` runs the LRAA in a released `lraa-core` image (`$LRAA_SIF`,
  default v0.51.1); point `$PASA_XG_LRAA` or `--lraa_cmd` at it.
  `scripts/lraa_dev.sh` runs the October `pasa_mode_v2` checkout (v0.45.1 + fix 0b07fdc)
  that the paper experiments used.
- Wiki edits: edit in `wiki/`, commit and push there (it is the wiki's own repository),
  then commit the new submodule pointer here.
