"""Replay the four calculations and compare to the packaged JSON."""
from pathlib import Path
import subprocess
import json
import sys
from fractions import Fraction as F

root = Path(__file__).resolve().parent


def run():
    report = {}
    for name in ('check_design', 'check_reduction', 'short_proof', 'pair_certificate'):
        output = subprocess.run([sys.executable, '-O', '-B', '-X', 'utf8', name + '.py'],
                                cwd=root, capture_output=True, check=True)
        new = json.loads(output.stdout)
        old = json.loads((root / (name + '.json')).read_text(encoding='utf-8-sig'))
        if new != old:
            raise ValueError('Difference in '+name)
        report[name] = new
        print('PASS', name)
    counts = report['check_design']
    if sum(v['paths'] for v in counts.values()) != 187200:
        raise ValueError('draw counts')
    hand = report['short_proof']
    pairs = report['pair_certificate']
    for a,b in [('r6','grid5'),('replication_limit','grid5_limit')]:
        if F(hand[a]['gap']) != F(pairs[b]['gap']) or F(hand[a]['relaxed']) != F(pairs[b]['relaxed']['excess']):
            raise ValueError('proof comparison')
        if len(hand[a]['deviations']) != 18:
            raise ValueError('deviation count')
    raw = report['check_reduction']
    if F(raw['6']['grid5_S_infty']) != F(pairs['grid5']['unrestricted_min']):
        raise ValueError('baseline from original stopping rule')
    if [raw[r]['alphabet_tests'] for r in ('2','3')] != [50,450]:
        raise ValueError('equality patterns')
    if F(pairs['grid5_limit']['ratio']) != F(3483,33400733):
        raise ValueError('limit normalization')
    if F(pairs['grid5']['unrestricted_min'])+F(pairs['grid5']['relaxed']['excess']) != F(249879908539,261468480):
        raise ValueError('finite normalization')
    if sum(p['forced_pairs'] for name,p in pairs.items() if name!='roots') != 130:
        raise ValueError('number of forced-pair calculations')
    print('PASS 187200 paths, 130 forced pairs, finite and limiting comparisons')


if __name__ == '__main__':
    run()
