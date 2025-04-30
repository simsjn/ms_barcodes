Once you have MS raw files in an annotated location, you can process the data quickly with DIA-NN. 
NOTE: you can always run $ms_app 0_setup to refresh the folder without deleting any items.
NOTE: Any step with `/software/lab/ms_barcoding/packages/s/oldapp.sh submit commands/{some_command.list}` can be modified to submit to slurm (or run a command one at a time) however you see fit. The commands will be in `commands/{some_command.list}` 


0. setup variables and run directory (with or without google drive api)
ms_app='/path/to/ms_barcoding/packages/postdoc/scripts/ms_app.sh'
mkdir ms_processing 
cd ms_processing
cp /path/to/ms_barcoding/pipelines/3_ms_analysis/config.yaml .
#MODIFY /path/to/ms_barcoding/pipelines/3_ms_analysis/config.yaml with barcode library MS information. See /path/to/ms_barcoding/packages/3_ms_analysis/example/config.yaml for details.
#NOTE if you don't want to use or setup google drive, you can modify /path/to/ms_barcoding/pipelines/1_chip_ordering/config_no_google_drive.yaml. Supplementary files can be found in 1_chip_ordering/no_google_drive_sample_files/


1. inspect ms_app options with (otpional):
$ms_app


2. setup up analysis directory & pipeline:
$chip_app 0_setup


3. Check that the output makes sense and has your files properly annotated. Here's an example output that looks good!
Wrote 26 samples to samples.csv
  Injection: 1 (0 with SEC elution volumes)
  Insoluble: 1 (0 with SEC elution volumes)
  SEC: 24 (24 with SEC elution volumes)
Linked .raw files in input/
Loaded 8,309 entries from ../example_files/Tetrahedral_set_1_designs.csv
  Wrote design info to designs.csv
  Wrote fasta reference (concatenated barcodes) to barcodes_by_design.fa
  Wrote UNIPROT-style fasta reference (concatenated barcodes) to UNIPROT_barcodes_by_design.fa


4. convert .raw files to .mzML files
/path/to/ms_barcoding/packages/s/app.sh submit commands/0_convert_raw.list --cpus=1 --memory=4g


5. quantify barcodes in all samples using DIA-NN
/software/lab/ms_barcoding/packages/s/app.sh submit commands/2_diann.list --cpus=4 --memory=16g


6. check out your output file, which will be in diann/report.parquet 
