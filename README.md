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
