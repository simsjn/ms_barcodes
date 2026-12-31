# input/

`ms_app 0_setup` populates this directory. It reads the sample table, finds the Thermo `.raw`
file for each run in its annotated location, and symlinks them here — the step that prints
`Linked .raw files in input/`. Nothing in this directory is written by hand.

The links this example was built with pointed at an Institute for Protein Design path
(`/projects/ms/UWPR_Exploris/...`) and so were dangling in every other clone. They have been
removed rather than shipped broken; `0_setup` recreates them against whatever location you give
it, and the links themselves are now gitignored.

## Which raw files this example uses

The 26 runs are the 20231220 tetrahedra DIA acquisition, `MS_1444.raw` through `MS_1469.raw`.
Each is named in `../commands/0_convert_raw.list`, one ThermoRawFileParser invocation per file,
which is the authoritative list.

They are deposited in ProteomeXchange under **PXD059224**. Download them there, put them
wherever you like, point the sample table at that location, and run `ms_app 0_setup`; or drop
the files straight into this directory, since the conversion commands read `input/MS_*.raw`.
