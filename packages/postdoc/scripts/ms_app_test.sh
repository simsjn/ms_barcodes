#!/bin/sh

ENV="/home/dfeldman/.conda/envs/df_test"

if [ "$CONDA_PREFIX" != "$ENV" ]
then
    source activate $ENV
fi

PYTHONPATH=/home/dfeldman/packages python /home/dfeldman/packages/postdoc/flycodes/ms_app.py "$@"

<<'###EXAMPLES'

###EXAMPLES
