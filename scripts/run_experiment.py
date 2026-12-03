#!/usr/bin/env python
"""Run the pipeline without the notebook:  python scripts/run_experiment.py patch_data/JM261117"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "src"))
from jclamp import experiment  # noqa: E402

r = experiment.run(sys.argv[1], os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
print("outputs in", r["outroot"])
