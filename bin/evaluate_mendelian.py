#!/usr/bin/env python3
"""Editable entry point for basic SV Mendelian consistency evaluation."""
import sys
from trio_utils import main

if __name__ == '__main__':
    sys.argv.insert(1, 'evaluate')
    main()
