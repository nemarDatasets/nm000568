# Conversion workspace

The scripts use the environment variable R for a working directory. The default `<workspace>` is a placeholder. The converter reads inputs under `work/d1k-011/sourcedata_zenodo` relative to R, grouped by Zenodo record number, and writes to `work/d1k-011/bids`. It also uses intermediate files in that workspace. Use a separate working directory to avoid overwriting curated metadata.
