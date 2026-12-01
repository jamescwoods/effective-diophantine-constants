"""Verify both ordinary Laurent certificates; no profile optimizer is necessary."""
import subprocess
import sys
from pathlib import Path

def main():
    here = Path(__file__).resolve().parent
    for tag in ('four', 'five4'):
        result = subprocess.run([sys.executable, str(here / 'check.py'), tag + '_win.json'], text=True, capture_output=True, check=True)
        expected = (here / (tag + '.out')).read_text()
        if result.stdout != expected:
            raise SystemExit('Certificate transcript mismatch for ' + tag)
        print(result.stdout, end='')

if __name__ == '__main__':
    main()
