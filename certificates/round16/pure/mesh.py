"""Compile and replay the finite prime-sum refinement in a temporary directory."""
from pathlib import Path
from tempfile import TemporaryDirectory
from subprocess import run
from shutil import which
if __name__=='__main__':
    with TemporaryDirectory() as t:
        src=Path(__file__).with_name('prime_envelope.cpp'); exe=Path(t)/'mesh'
        run([which('c++') or 'c++','-std=c++17','-O3',str(src),'-o',str(exe)],check=True)
        run([str(exe)],check=True)
