# MS Barcoding

This GitHub repository contains code to generate barcode libraries as described in our [preprint](https://www.biorxiv.org/content/10.1101/2025.02.24.639402v1), titled:

> **Massively parallel assessment of designed protein solution properties using mass spectrometry and peptide barcoding**

This repo uses [Apptainer](https://apptainer.org/) to manage package dependencies. Apptainers take under 1 hour to install on a typical computer.

For questions or issues, please contact [simsjn@uw.edu](mailto:simsjn@uw.edu) or [jnsims56@gmail.com](mailto:jnsims56@gmail.com).


## Overview:

The use of peptide barcoding technology enables the characterization of large libraries of proteins expressed in a single pool. Building off of previous work, we have generated a protocol to 1) generate libarires of barcodes designed to separate efficiently on reverse-phase liquid chromatography, ionize efficiently, and ultimately be accurately quantified in data-independent acquisition (DIA) protocols using Orbitrap mass spectrometers. To simplify the experimental pipeline, we have written a series of pipelines to 1) generate barcode libraries with favorable detection properties, 2) uniquely link barcodes to a set of input protein sequences, 3) analyze next-generation sequenceing (NGS) data to evaluate library coverage, and 4) process DIA data using DIA-NN. Each of these steps is carried out in a separate pipeline with package dependencies contained within the ms_barcoding apptainer image. 


<p align="center">
  <img src="images/MS_barcodes_intro.png" alt="Barcode Diagram"/>
</p>

---

## Table of Contents

- [Installation](#installation)
- [Usage](#usage)
- [Reproducing the paper's figures](#reproducing-the-papers-figures)
- [Data](#data)
- [Citing](#citing)
- [License](#license)

---

## Installation

### 0. Clone the repository

```bash
git clone https://github.com/simsjn/ms_barcodes.git
cd ms_barcodes
```

### 1. Setup DIA-NN

Download [DIA-NN-2.0-Academia-Linux](https://github.com/vdemichev/DiaNN/releases/tag/2.0)

Enter the DIA-NN folder: `cd DIA-NN`

Move DIA-NN-2.0-Academia-Linux.zip into this folder and unzip it: `unzip DIA-NN-2.0-Academia-Linux.zip`

If you have this file, build the apptainer image: `sh make-docker.sh`

Otherwise you can build it from the included .def file: `apptainer build diann-2.0.sif diann-2.0.0.def`

Symbolically link the image in the apptainer folder: 
```bash
cd apptainers

ln -s ../DIA-NN/diann-2.0.sif . 

ln -s ../DIA-NN/diann-2.0.0.def .
```


### 2. Build ms_barcoding apptainer

Enter the apptainer directory: `cd apptainers`

Build the `ms_barcoding` apptainer: `apptainer build ms_barcoding.sif ms_barcoding.def` 



## Usage

Barcode generation, library generation, NGS analysis, and DIA analysis examples can be found in `pipelines/`

---

## Reproducing the paper's figures

The figures come from `MS_barcode_data_processing.ipynb`. The same code is also split by
figure into standalone scripts, so Jupyter is not needed:

```bash
python -m venv .venv && . .venv/bin/activate
pip install -r requirements-figures.txt

# the Zenodo archives below, unpacked into one directory
export MS_BARCODES_DATA=/path/to/unpacked/deposit

python make_figures.py --list          # what each script draws
python make_figures.py                 # every figure
python make_figures.py fig3 fig5       # or just these
```

Panels are written to `figures/<script>/<panel>.png` at 300 dpi. Set `MS_BARCODES_FIGURES`
to put them somewhere else. The archives can be unpacked side by side or merged into one
tree; `scripts/paper/paths.py` resolves either layout, and says what it looked for when a
file is missing.

`requirements-figures.txt` is deliberately smaller than `apptainers/ms_barcoding.yaml`: the
figures need neither OpenMS nor ProteoWizard, and they need pandas 2.1 or newer, whereas
barcode generation pins `pandas<2` for `koinapy`. Keep the two environments separate.

See `scripts/paper/figures/README.md` for which script draws which figure.

---

## Data

| what | where |
| --- | --- |
| Processed data for every figure | Zenodo [10.5281/zenodo.24738976](https://doi.org/10.5281/zenodo.24738976) |
| Raw mass spectrometry data | ProteomeXchange PXD059224 |
| Raw sequencing data | NCBI SRA PRJNA1255388 |

The barcode libraries themselves are in `barcode_libraries/` and need no download.

---

## Citing

Please cite the paper, and this repository by the DOI of the release you used.
`CITATION.cff` carries the metadata, and GitHub's "Cite this repository" link renders it.

---

## License

MIT — see [LICENSE](LICENSE).
