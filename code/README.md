# Conversion code

The original converter in `d1k011_convert.py` reads the two Zenodo releases and writes BrainVision files. It uses the helpers `o5c_B_common.py` and `b3w3_common.py`. The initial output preceded deduplication and subsequent metadata and privacy edits.

The historical correction script `fix_20261017_io015j.py` documents the comparison with the retained waveform. Its edit mode expects the original intermediate files, including a probe and a detailed conversion report. Only the aggregate conversion results are retained in `conversion_report.json`. See PATHS.md for the original input layout.
