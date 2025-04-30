#!/bin/sh

script_path="$(readlink -f "$(readlink -f "${BASH_SOURCE[0]}")")"
script_dir="$(cd "$(dirname "${script_path}")" && pwd)"
package_dir="$(dirname "${script_dir}")"
package_parent_dir="$(dirname "${package_dir}")"
ms_barcoding_dir="$(dirname "${package_parent_dir}")"


export PYTHONPATH=$ms_barcoding_dir/apptainers:$ms_barcoding_dir/DIA-NN/diann-2.0:$ms_barcoding_dir/packages
export PATH=/opt/micromamba:$PATH

apptainer exec $ms_barcoding_dir/apptainers/ms_barcoding.sif micromamba run -n ms_barcoding python $ms_barcoding_dir/packages/postdoc/flycodes/ngs_app.py "$@"


<<'###EXAMPLES'

NGS_APP=/home/dfeldman/s/ngs_app.sh
$NGS_APP

# set up an example analysis
mkdir example/
cd example/
ln -s /home/dfeldman/NGS/20210425_DF/fastq .
$NGS_APP pipeline

###EXAMPLES
