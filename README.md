# Instructions written and tested by JNS on 20250301
1. Setup DIA-NN

Download DIA-NN-2.0-Academia-Linux from https://github.com/vdemichev/DiaNN/releases/tag/2.0
Enter the DIA-NN folder: `cd DIA-NN`
Move DIA-NN-2.0-Academia-Linux.zip into this folder and unzip it: `unzip DIA-NN-2.0-Academia-Linux.zip`
If you have build the apptainer image: `sh make-docker.sh`
Otherwise you can build it from the included .def file: `apptainer build diann-2.0.sif diann-2.0.0.def`
Symbolically link the image in the apptainer folder: `cd apptainers ; ln -s ..:DIA-NN/diann-2.0.sif . ; ln -s ../DIA-NN/diann-2.0.0.def .`


2. build apptainer

Enter the apptainer directory: `cd apptainers`
Build the ms_barcoding apptainer: `apptainer build ms_barcoding.sif ms_barcoding.def` 
