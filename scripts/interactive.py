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

IPython.get_ipython().run_line_magic('load_ext', 'autoreload')
IPython.get_ipython().run_line_magic('autoreload', '2')
IPython.get_ipython().run_line_magic('matplotlib', 'inline')

from . import paper
from .utils import *
from .paper import common, DF, js
from .paper.common import load_dataset, paper_context
from .pdb_tools import (concatenate_chains, read_pdb, 
    read_pdb_sequences, parse_pdb_sequences, write_pdb)

from matplotlib_inline.backend_inline import set_matplotlib_formats
