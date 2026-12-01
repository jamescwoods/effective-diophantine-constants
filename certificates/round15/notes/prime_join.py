"""Exact outward checks of the global error used at large prime endpoints."""
from fractions import Fraction as F
from pathlib import Path

def run():
    data = (Path(__file__).parent / 'table8.txt').read_text().splitlines()
    rows = [(int(b), F(e)) for b,e in (row.split() for row in data if not row.startswith('#') and row)]
    assert rows == sorted(rows) and len(rows) == 58
    assert [b for b,e in rows if 100 <= b <= 3000] == list(range(100,1100,100)) + [1500,2000,2500,3000]
    error = max(max(e for b,e in rows if 100 <= b < 3000), F('4.60e-14'))
    assert error == F('2.45299e-12')
    # exp(50) > 2^70 using log 2 < 0.7; e^0.7>2 by a positive Taylor partial sum.
    assert sum(F(7,10)**k / __import__('math').factorial(k) for k in range(6)) > 2
    assert error + F('1.42620')/2**70 < F('2.46e-12')
    print('For x>=exp(100), relative psi error <=2.45299e-12; relative theta error <2.46e-12.')

if __name__ == '__main__':
    run()
