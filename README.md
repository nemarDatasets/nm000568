[![DOI](https://img.shields.io/badge/DOI-10.82901%2Fnemar.nm000568-blue)](https://doi.org/10.82901/nemar.nm000568)

# Delta Oscillation Coupled Propagating Fast Ripples Precede Epileptiform Discharges

This raw BIDS-iEEG dataset contains 44 BrainVision recordings from 12 participants with focal epilepsy. These are the interictal NREM sleep blocks released for figure generation, a subset of the 46 patients studied by Weiss et al. (2022). Together the blocks span 7.33334 hours. Each recording contains one uninterrupted sequence of samples from a single source array. Runs are separate blocks and should not be concatenated as a continuous night.

## Source

Shennan Weiss released both parts on Zenodo under CC-BY-4.0 (see LICENSE). Please cite both records and the article.

- Part I, v1, https://doi.org/10.5281/zenodo.6529724
- Part II, v1, https://doi.org/10.5281/zenodo.6532325
- Weiss et al. (2022), *Neurobiology of Disease* 175, 105928. https://doi.org/10.1016/j.nbd.2022.105928

## File selection

All 35 MATLAB files in Part I contributed one recording each. Of the 14 files in Part II, 12 contain signals. The conversion used every signal file except `IO015J_s1_block2.mat`, `IO015J_s1_block3.mat` and `IO015J_s1_block4.mat`. Their signal arrays duplicate `IO015J_s1_block1.mat`, which is included once. This leaves nine distinct recordings from Part II. The two other files, `IO015J_s1_chnames.mat` and `IO022J_s2_chnames.mat`, supplied or confirmed channel labels.

The native MATLAB files, electrode coordinates and the authors' separate analysis database are outside this release. The electrode tables use n/a for unavailable coordinates. The scans tables list the BIDS headers without acquisition times or source filenames.

## File layout

Each participant directory contains a scans table and an ieeg directory. Each BrainVision recording has a .vhdr header, .eeg data file and .vmrk marker file alongside a JSON sidecar and a channels table. The quality report is in `derivatives/neuralreport/report.html`.

The 44 recordings have 44 headers and 44 marker files. Git annex tracks the 44 signal files and 44 headers. The marker files and quality report are stored directly in Git.

`derivatives/superseded_headers/` keeps four de-identified BrainVision headers and their four marker files from an earlier revision, when the block in `IO015J_s1_block1.mat` to `block4.mat` was written four times as runs 01 to 04. The four `.eeg` entries beside them are git-annex pointers to the same stored object as `sub-IO015J_task-sleep_ieeg.eeg`, so each header resolves. They are provenance records, not four more recordings. Do not count or analyse them as additional data. This release therefore contains 48 header files (44 current, 4 superseded) and 48 marker files.

## Acquisition and conversion

`task-sleep` denotes an approximately ten-minute block of interictal NREM sleep. Where present, `run-NN` preserves the block number in the source filename. The study used Nihon Kohden JE-120 systems (0.1–600 Hz bandwidth). UCLA used a scalp electrode at Fz as the reference and Thomas Jefferson University used a white-matter contact. Site assignments in participants.tsv and the corresponding references in the sidecars follow the conversion's interpretation of the source naming convention.

Acquisition and output sampling rates are both 2000 Hz. The converter in `code/d1k011_convert.py` used the peak absolute value of each MATLAB array to infer scaling. It multiplied values by one million when the peak was below one and otherwise retained the numerical scale. It wrote float32 BrainVision data with microvolt units and omitted rows labelled EDF Annotations. The marker files contain no event entries.

Across recordings the channel totals are 80, 110, 161, 167, 186, 191, 192, 193, 219, 257 and 263. These counts include SEEG and any scalp EEG, ECG, EMG, EOG, trigger and miscellaneous channels. Each channels table gives the types and marks flat channels as bad.

## Ethics

Weiss et al. (2022) describe approval and consent in [Materials and methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC12323987/).

> All data were acquired with approval from the local institutional review board (IRB) at Thomas Jefferson University (TJU) and University of California, Los Angeles (UCLA). Informed consent was given at each clinical center.
