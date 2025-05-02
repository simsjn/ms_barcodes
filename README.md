# Instructions written and tested by JNS on 20250301
1. Download prosit: "git clone https://github.com/kusterlab/prosit.git"

cd prosit/
mkdir models
cd models/

Downlaod models: model_fragmentation_prediction.zip and model_irt_prediction.zip from https://figshare.com/projects/Prosit/35582
Put the zip files into the models/ directory and unzip them to create two subdirectories: model_irt_prediction/ and prosit1/

Rename directories to "irt" and "spectra"
mv model_irt_prediction irt
mv prosit1 spectra

2. Setup DIA-NN

Download DIA-NN-2.0-Academia-Linux from https://github.com/vdemichev/DiaNN/releases/tag/2.0
Enter the DIA-NN folder: `cd DIA-NN`
Move DIA-NN-2.0-Academia-Linux.zip into this folder and unzip it: `unzip DIA-NN-2.0-Academia-Linux.zip`
If you have build the apptainer image: `sh make-docker.sh`
Otherwise you can build it from the included .def file: `apptainer build diann-2.0.sif diann-2.0.0.def`
Symbolically link the image in the apptainer folder: `cd apptainers ; ln -s ..:DIA-NN/diann-2.0.sif . ; ln -s ../DIA-NN/diann-2.0.0.def .`


3. build apptainer

Enter the apptainer directory: `cd apptainers`
Build the ms_barcoding apptainer: `apptainer build ms_barcoding.sif ms_barcoding.def` 
