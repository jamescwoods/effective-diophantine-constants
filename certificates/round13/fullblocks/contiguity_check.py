"""Build the GMP contiguity verifier and compare its unreconstructed exact forms."""
from hashlib import sha256
from pathlib import Path
from subprocess import run, check_output
from tempfile import TemporaryDirectory
from argparse import ArgumentParser
import re

HERE = Path(__file__).resolve().parent
WHOLE = '5f7ea4ee319bfbb377bafe2991cc443ed59429c0e4876fcc6a36d6872bd1aa24'


def audit(output=None):
    expected = dict((int(n), h) for n, h in re.findall(
        r'^block (\d+) .*?primitive SHA256 ([a-f0-9]{64})$',
        (HERE / 'reconstruct.out').read_text(), re.MULTILINE))
    assert len(expected) == 8
    with TemporaryDirectory() as tmp:
        executable = Path(tmp) / 'contiguity'
        run(['g++', '-O2', '-std=c++17', str(HERE / 'contiguity.cpp'),
             '-lgmpxx', '-lgmp', '-o', str(executable)], check=True)
        raw = check_output([executable, 'full', '8'])
    lines = raw.splitlines(keepends=True)
    assert len(lines) == 24
    for n in range(1, 9):
        chunk = lines[3*(n-1):3*n]
        for j, line in enumerate(chunk):
            parts = line.split()
            assert len(parts) == 6 and (int(parts[0]), int(parts[1])) == (n, j)
        digest = sha256(b''.join(chunk)).hexdigest()
        assert digest == expected[n]
        print('Exact contiguity block', n, 'matches all three rational pairs:', digest)
    assert sha256(raw).hexdigest() == WHOLE
    print('Whole literal-block hex transcript SHA256:', WHOLE)
    if output is not None:
        output.write_bytes(raw)


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--dump', type=Path, help='write optional signed-hex exact fraction data')
    audit(parser.parse_args().dump)
