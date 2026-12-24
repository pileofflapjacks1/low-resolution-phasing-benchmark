"""Folders used by every script here. WORK holds large intermediate files and is not kept in git."""
import os
ROOT = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(ROOT, 'data', '')
WORK = os.path.join(ROOT, 'work', '')
ROTATION = os.path.join(ROOT, 'rotation', '')
os.makedirs(WORK, exist_ok=True)
