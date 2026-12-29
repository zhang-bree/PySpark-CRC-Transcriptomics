"""Offline integrity and consistency checks, without patient data."""
import csv
from decimal import Decimal, ROUND_HALF_UP
import hashlib
from pathlib import Path

root = Path(__file__).resolve().parents[1]
def require(ok, detail):
    if not ok:
        raise SystemExit("FAIL: " + detail)

def rows(name):
    with (root / 'results' / name).open(encoding='utf-8-sig', newline='') as stream:
        return list(csv.DictReader(stream, delimiter='\t'))

metrics = rows('key_metrics.tsv')
require(len(metrics) == 14, 'expected 14 metrics')
for row in metrics:
    target = Decimal(row['论文值'])
    actual = Decimal(row['结果表数值'])
    value = actual.quantize(Decimal('0.001'), rounding=ROUND_HALF_UP) if target < 1 else actual
    require(value == target, row['指标'])
sets = {}
for name, n in [('all', 202), ('up', 49), ('down', 153)]:
    data = rows('common_genes/common_' + name + '.tsv')
    sets[name] = {(r['canonical_symbol'], r['direction']) for r in data}
    require(len(data) == len({g for g,d in sets[name]}) == n, name)
    require(all(g and (name == 'all' or d == name) for g,d in sets[name]), name)
require(sets['all'] == sets['up'] | sets['down'], 'gene union')
for line in (root/'results/checksums.txt').read_text().splitlines():
    expected, rel = line.split('  ', 1)
    payload = (root/rel).read_bytes().replace(b'\r\n', b'\n')
    require(hashlib.sha256(payload).hexdigest() == expected, rel)
print('PASS: 14 metrics, 202 genes (49 up, 153 down), result checksums.')
