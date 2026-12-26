"""Check the numbers in the paper.

python3 verify.py          rebuilds the checkers and reruns the smaller certificates
python3 verify.py --all    reruns every row (the largest need several GB of memory)
"""
import csv
import math
import re
import subprocess
import sys

RECORDS = [  # d, m, r, types, 10000q
    (2, 1, 9, 7, 5436), (2, 4, 9, 2480, 5664), (2, 8, 4, 13634, 5698), (2, 14, 4, 66134, 5704),
    (2, 10, 5, 692062, 5713), (2, 12, 5, 1883566, 5718), (2, 14, 5, 4292048, 5720),
    (3, 1, 3, 13, 5086), (3, 2, 4, 417, 5113), (3, 4, 4, 228034, 5126), (3, 9, 3, 97039, 5128),
    (3, 15, 3, 291511, 5129)]
ANCESTORS = [(2, 5, 58, 5573), (2, 9, 3202, 5616), (2, 13, 174557, 5637), (2, 15, 1273438, 5644),
             (2, 17, 9237440, 5650)]  # d, m, types, 10000q
SECOND = [(2, 4, 9, 2480, 5664), (2, 8, 4, 13634, 5698), (3, 2, 4, 417, 5113)]

everything = '--all' in sys.argv
failed = []


def check(ok, text):
    print(('PASS ' if ok else 'FAIL ') + text, flush=True)
    if not ok:
        failed.append(text)


def run(*args):
    return subprocess.run([str(a) for a in args], capture_output=True, text=True).stdout


for name in ('check_occ', 'check_d'):
    subprocess.run(['c++', '-O3', '-std=c++17', name + '.cpp', '-o', name], check=True)

for d, m, r, types, num in RECORDS:
    if not everything and types > 100000:
        continue
    out = run('./check_occ', d, m, r, num)
    check(' types=%d ' % types in out and ' violations=0 PASS' in out,
          'records: d=%d m=%d r=%d q=%.4f' % (d, m, r, num / 1e4))

for d, m, types, num in ANCESTORS:
    if not everything and types > 100000:
        continue
    out = run('./check_d', d, m, num)
    check(' types=%d ' % types in out and ' violations=0 PASS' in out, 'ancestors: d=%d m=%d q=%.4f' % (d, m, num / 1e4))

for d, m, r, types, num in SECOND:
    out = run(sys.executable, 'check_occ2.py', d, m, r, '%d/10000' % num)
    check(' types=%d ' % types in out and ' violations=0 PASS' in out,
          'second implementation: d=%d m=%d r=%d q=%.4f' % (d, m, r, num / 1e4))

# the table and the two rates as printed in the paper
tex = open('zombie-local-weights.tex', encoding='utf-8').read()
table = re.findall(r'^([23]) & (\d+) & (\d+) & ([\d\\,]+) & 0\.(\d{4}) & (\d\.\d{5})\\\\', tex, re.M)
printed = [(int(d), int(m), int(r), int(t.replace('\\,', '')), int(q)) for d, m, r, t, q, _ in table]
check(sorted(printed) == sorted(RECORDS), 'Table 1 lists the certificates checked here')
check(all(abs(int(q) / (10000 - int(q)) - float(lam)) < 5.1e-6 for *_, q, lam in table),
      'last column of Table 1 is q/(1-q), rounded')
check('5720/4280' in tex and '5129/4871' in tex and max(q for d, _, _, _, q in RECORDS if d == 2) == 5720
      and max(q for d, _, _, _, q in RECORDS if d == 3) == 5129, 'the two rates of Theorem 1.1')

rows = list(csv.DictReader(open('sim.csv')))
for row in rows:
    if row['n'] == '2':
        lam, runs, est = float(row['lambda']), int(row['runs']), float(row['probability'])
        p = lam / (1 + lam)   # P(Z >= 2) = p exactly
        check(abs(est - p) < 5 * math.sqrt(p * (1 - p) / runs), 'simulation: P(Z>=2)=p at lambda=%.4f' % lam)
at = {(round(float(row['lambda']), 4), int(row['n'])): int(row['count']) for row in rows}
check(at[(1.3364, 1000)] == 0, 'simulation: no run reached Z=1000 at lambda_2')
check(0.045 < at[(2.0, 2000)] / 200000 < 0.055, 'simulation: about one run in twenty reached Z=2000 at lambda=2')

print('%d check(s) failed' % len(failed))
sys.exit(1 if failed else 0)
