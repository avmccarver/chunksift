import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)                    # for tests/synth.py
sys.path.insert(0, os.path.dirname(HERE))   # for the chunksift package
