#!/bin/sh
set -euo pipefail

script_path="$(readlink -f "$(readlink -f "${BASH_SOURCE[0]}")")"
script_dir="$(cd "$(dirname "${script_path}")" && pwd)"
package_dir="$(dirname "${script_dir}")"
package_parent_dir="$(dirname "${package_dir}")"
ms_barcoding_dir="$(dirname "${package_parent_dir}")"


export PYTHONPATH=$ms_barcoding_dir/apptainers:$ms_barcoding_dir/DIA-NN/diann-2.0:$ms_barcoding_dir/packages
export PATH=/opt/micromamba:$PATH

apptainer exec $ms_barcoding_dir/apptainers/ms_barcoding.sif micromamba run -n ms_barcoding python $package_dir/flycodes/chip_app.py "$@"

<<'###EXAMPLES'

CHIP_APP=/home/dfeldman/s/chip_app.sh
$CHIP_APP

# set up an example chip

CONFIG=/home/dfeldman/s/chips/chip162_AS.yaml
mkdir example/
cd example/
ln -s $CONFIG config.yaml
$CHIP_APP setup

###EXAMPLES
