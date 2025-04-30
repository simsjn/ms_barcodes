#!/bin/sh


PYTHONPATH=/home/dfeldman/packages:/home/dfeldman/misc/extra_python/ngs_app /home/simsjn/apptainers/chip_app.sif /home/simsjn/scripts/dfeldman/ngs/ngs_app.py "$@"

<<'###EXAMPLES'

NGS_APP=/home/dfeldman/s/ngs_app.sh
$NGS_APP

# set up an example analysis
mkdir example/
cd example/
ln -s /home/dfeldman/NGS/20210425_DF/fastq .
$NGS_APP pipeline

###EXAMPLES
