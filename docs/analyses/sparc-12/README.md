# The curves of this project

Twelve rotation curves of disk galaxies of the SPARC database: F. Lelli, S. S. McGaugh and J. M. Schombert, SPARC: Mass Models for 175 Disk Galaxies with Spitzer Photometry and Accurate Rotation Curves, Astron. J. 152 (2016) 157, doi:10.3847/0004-6256/152/6/157. Its files are Zenodo record 16284118, under CC BY 4.0.

The galaxies are those of quality flag 1, inclined by 30 degrees at least, with no bulge and 15 points at least, then twelve at even steps of their luminosity. Each curve is `traces/gNN.csv`, numbered in the order of the luminosity and not named, so that a blind run on this folder finds no analysis of them. `baryons.csv` holds the gas and disk velocities of the same table, and `description.toml` the covariates of each curve. The folder is the input of [`../sparc`](../sparc/README.md), and, with its `model.py`, it is a twinfit project: `python -m twinfit loop DIR` runs on a copy of it.
