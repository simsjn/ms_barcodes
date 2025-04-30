#!/bin/sh


script_path="$(readlink -f "$(readlink -f "${BASH_SOURCE[0]}")")"
script_dir="$(cd "$(dirname "${script_path}")" && pwd)"
package_dir="$(dirname "${script_dir}")"
package_parent_dir="$(dirname "${package_dir}")"
ms_barcoding_dir="$(dirname "${package_parent_dir}")"


export PYTHONPATH=$ms_barcoding_dir/apptainers:$ms_barcoding_dir/DIA-NN/diann-2.0:$ms_barcoding_dir/packages
export PATH=/opt/micromamba:$PATH

apptainer exec $ms_barcoding_dir/apptainers/ms_barcoding.sif micromamba run -n ms_barcoding python $ms_barcoding_dir/packages/postdoc/flycodes/ms_app.py "$@"

<<'###EXAMPLES'

MS_APP=/home/dfeldman/s/ms_app.sh
$MS_APP

# set up an example analysis
CONFIG=/home/dfeldman/packages/postdoc/scripts/ms/3_IPD_rolls.yaml
mkdir example/
cd example/
ln -s $CONFIG config.yaml
$MS_APP setup

###EXAMPLES
