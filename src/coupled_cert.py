#!/usr/bin/env python3
"""Entry point for the coupled certificate group. Reference data are read-only."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'audit'))
from verify_all import main
if __name__ == '__main__':
    sys.argv[1:1]=['--group','coupled']
    sys.exit(main())
