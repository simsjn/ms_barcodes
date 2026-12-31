"""Common imports for interactive work
"""
from collections import Counter
from glob2 import glob
import logging
import os
import re
import sys

from natsort import natsorted, natsort_keygen
import numpy as np
import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
import matplotlib as mpl

import warnings
from math import ceil
from functools import partial
from pandas import IndexSlice as pdx
from tqdm.auto import tqdm
import IPython
from IPython.display import display, Image

# These are IPython magics and only exist inside a kernel. Guarded so the module can also be
# imported by plain Python - importing it outside a notebook used to raise AttributeError on
# None, which made the analysis modules unimportable outside Jupyter and untestable.
_ipython = IPython.get_ipython()
if _ipython is not None:
    _ipython.run_line_magic('load_ext', 'autoreload')
    _ipython.run_line_magic('autoreload', '2')
    _ipython.run_line_magic('matplotlib', 'inline')

from . import paper
from .utils import *
from .paper import common, DF, js
from .paper.common import load_dataset, paper_context
from .pdb_tools import (concatenate_chains, read_pdb, 
    read_pdb_sequences, parse_pdb_sequences, write_pdb)

from matplotlib_inline.backend_inline import set_matplotlib_formats
