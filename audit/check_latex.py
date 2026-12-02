#!/usr/bin/env python3
"""Fail if the final LaTeX pass contains warnings, broken references or bad boxes."""
from pathlib import Path
import sys,re
p=Path(sys.argv[1]);s=p.read_text(errors='replace');bad=[line for line in s.splitlines() if re.search(r'(?:(?:LaTeX|Package [^:]+|Class [^:]+|pdfTeX|hyperref) Warning|Overfull|Underfull|undefined references|^!|Warning:)',line,re.I)]
if bad:print('\n'.join(bad));sys.exit(1)
assert 'Output written on ' in s
print('PASS final LaTeX log: no warnings, bad boxes, or undefined references.')
