# MS Barcoding

This GitHub repository contains code to generate barcode libraries as described in our [preprint](https://www.biorxiv.org/content/10.1101/2025.02.24.639402v1), titled:

> **Massively parallel assessment of designed protein solution properties using mass spectrometry and peptide barcoding**

This repo uses [Apptainer](https://apptainer.org/) to manage package dependencies.

For questions or issues, please contact [simsjn@uw.edu](mailto:simsjn@uw.edu).

---

## Table of Contents

- [Installation](#installation)
- [Usage](#usage)
- [Features](#features)
- [Contributing](#contributing)
- [License](#license)

---

## Installation

### 0. Clone the repository

```bash
git clone https://github.com/simsjn/ms_barcodes.git
cd ms_barcodes

0. Clone repository
git clone https://github.com/simsjn/ms_barcodes.git
Enter the ms_barcodes directory: `cd ms_barcodes`


1. Setup DIA-NN
Download DIA-NN-2.0-Academia-Linux from https://github.com/vdemichev/DiaNN/releases/tag/2.0
Enter the DIA-NN folder: `cd DIA-NN`
Move DIA-NN-2.0-Academia-Linux.zip into this folder and unzip it: `unzip DIA-NN-2.0-Academia-Linux.zip`
If you have build the apptainer image: `sh make-docker.sh`
Otherwise you can build it from the included .def file: `apptainer build diann-2.0.sif diann-2.0.0.def`
Symbolically link the image in the apptainer folder: `cd apptainers ; ln -s ..:DIA-NN/diann-2.0.sif . ; ln -s ../DIA-NN/diann-2.0.0.def .`


2. build apptainer
Enter the apptainer directory: `cd apptainers`
Build the ms_barcoding apptainer: `apptainer build ms_barcoding.sif ms_barcoding.def` 

```

## Usage

