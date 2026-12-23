"""Recover a 94-product prefix from a stored 22-row dual selection."""
from native import BANK, SCR, json, tryline
line, serial = json.loads((SCR/'dual.json').read_text())[str(BANK)]
if not tryline(line,serial):
    raise ValueError('Failed to complete the selected dual basis')
