"""Check the archived interval evidence using rational arithmetic."""

import hashlib
import json
import math
from decimal import Decimal, ROUND_FLOOR
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parent
STEP = Fraction(1, 50)
EXTENT = 16384
PI_LOW = Fraction('3.14159265358979323846')
PI_HIGH = Fraction('3.14159265358979323847')


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def ball(text):
    if '+/-' not in text:
        return Fraction(text), Fraction(text)
    center, radius = map(Fraction, text.strip('[]').split(' +/- '))
    require(radius >= 0, 'negative radius')
    return center - radius, center + radius


def sqrt_up(value):
    scale = 10**30
    return Fraction(math.isqrt(value * scale**2 // 1) + 1, scale)


def parameters(receipt):
    folder = ROOT / 'submission'
    path = folder / 'certificate.json'
    require(list(folder.iterdir()) == [path] and not path.is_symlink(), 'submission layout')
    raw = path.read_bytes()
    data = json.loads(raw)
    require(len(raw) <= 16384 and set(data) == {'version','method','regions','gamma'}, 'schema')
    require(data['version'] == 2 and data['method'] == 'regions_parity', 'protocol')
    gamma = data['gamma']
    rows = data['regions']
    require(abs(gamma) <= 1 and len(rows) <= 64, 'limits')
    pairs = []
    for row in rows:
        require(set(row) == {'k','weight'}, 'region schema')
        key, weight = row['k'], row['weight']
        require((key == 0 or 1e-6 <= key <= 4) and abs(weight) <= 128, 'region bounds')
        pairs.append([float(key), float(weight)])
    normalized = json.dumps(dict(regions=pairs, gamma=float(gamma)), allow_nan=False)+'\n'
    require(digest(normalized.encode()) == receipt['input_sha256'], 'coefficient digest')
    pairs = [(Fraction(key), Fraction(weight)) for key, weight in pairs]
    require(sum(abs(weight) for key, weight in pairs) <= 256, 'weight budget')
    return pairs, Fraction(gamma)


def tails(pairs, gamma, total, bound):
    zero = Fraction(EXTENT+1, EXTENT**2)/(2*PI_LOW)
    negative = positive = abs(gamma)+zero
    for key, weight in pairs:
        negative += abs(weight)*((sqrt_up(key/EXTENT)+Fraction(6, EXTENT))/(2*PI_LOW) if key else zero)
        positive += abs(weight)*(1/(PI_LOW*EXTENT) if key else zero)
    error = Fraction(1, 10**40)
    require(bound*(bound-error) > negative**2, 'negative tail')
    require((1+bound-error)*(total+bound-error) > positive**2, 'positive tail')


def bands(grid, total, moment, quadratic, bound):
    variation = 16/Fraction('2.718281828459045')**2
    diag = (2*moment*variation+8*quadratic)/PI_LOW
    off = (variation*(1+abs(total))+2*moment*(14+PI_HIGH/2))/(2*PI_LOW)

    def check(upper, frequency):
        logistic = Fraction(1, 10**19)
        curvature = max(logistic, abs(total)*logistic+diag/frequency)+off/frequency
        require(upper+curvature*STEP**2/8 < bound, f'outer interval at {frequency}')

    previous = 0
    for row in grid['absolute_frequency_bands']:
        start, stop = row['absolute_index_from'], row['absolute_index_to']
        require(start == previous < stop and not start < 800 < stop, 'band coverage')
        if start >= 800:
            check(ball(row['upper'])[1], start*STEP)
        previous = stop
    require(previous*STEP == EXTENT, 'extent')
    for row in grid['central'][:2]+grid['central'][-2:]:
        check(ball(row['upper'])[1], 16-STEP)


def central(rows, total, moment, bound):
    require([row['index'] for row in rows] == list(range(-800,801)), 'central coverage')
    determinants = []
    modulus = 0
    for row in rows:
        first, second, real, imag = [ball(row[name]) for name in ('a','d','z_real','z_imag')]
        products = [(left+bound)*(right+bound) for left in first for right in second]
        squares = [part**2+other**2 for part in real for other in imag]
        require(all(low*high > 0 for low, high in (real, imag)), 'off-diagonal sign')
        modulus = max(modulus, max(squares))
        determinants.append((min(products)-max(squares), max(products)-min(squares)))
    first = [1+bound]
    second = [abs(total)+moment+bound]
    off = [0]
    for order in range(1,5):
        factorial = math.factorial(order)
        first.append(2*factorial)
        second.append(abs(total)*2*factorial+4*moment*factorial/PI_LOW)
        off.append(((1+abs(total))*factorial+2*moment*(factorial+factorial//order))/PI_LOW)
    off[0] = sqrt_up(modulus)+off[1]*STEP/2
    fourth = sum(math.comb(4,index)*(first[index]*second[4-index]+off[index]*off[4-index])
                 for index in range(5))
    changes = [left[1]-2*mid[0]+right[1] for left,mid,right in
               zip(determinants, determinants[1:], determinants[2:])]
    floor = min(min(determinants[index][0], determinants[index+1][0])-
                max(0, max(changes[index-1], changes[index])+5*fourth*STEP**4/24)/8
                for index in range(1, len(determinants)-2))
    require(floor > 0, 'central determinant')
    return floor


def main():
    for line in (ROOT/'SHA256SUMS').read_text().splitlines():
        expected, name = line.split('  ', 1)
        require(digest((ROOT/name).read_bytes()) == expected, name)
    raw = (ROOT/'check_output.txt').read_bytes()
    require(raw == (ROOT/'trace/checker_verdict.json').read_bytes() and len(raw.splitlines()) == 1, 'verdict copies')
    verdict = json.loads(raw)
    require(verdict['valid'] is True and verdict['certified'] is True, 'certification')
    receipt = verdict['uniform_receipt']
    require(receipt['checked_finite_nodes'] == 1638401 and receipt['extent'] == EXTENT, 'grid size')
    require(receipt['input_sha256'] == verdict['input_sha256'], 'input provenance')
    for name, field in [('vertical-moments','moments'), ('local-receipt','local_receipt'), ('grid-evidence','grid_evidence')]:
        evidence = (ROOT/'trace'/f'{name}.json').read_bytes()
        require(digest(evidence) == receipt[field+'_sha256'], name)
        require(json.loads(evidence)['input_sha256'] == verdict['input_sha256'], name)
    grid = json.loads((ROOT/'trace/grid-evidence.json').read_bytes())
    require(grid['source_sha256'] == receipt['source_sha256'], 'grid provenance')
    low, high = ball(grid['step'])
    require(low <= STEP <= high and high-low < Fraction(1,10**30), 'step')
    pairs, gamma = parameters(receipt)
    total = sum(weight for key,weight in pairs)
    moment = sum(key*abs(weight) for key,weight in pairs)
    quadratic = sum(key**2*abs(weight) for key,weight in pairs)
    bound = Fraction(verdict['upper_bound'])
    require(Fraction('.03850') < bound < Fraction('.072448') and verdict['milestone']=='L3', 'milestone')
    gap = Decimal(verdict['upper_bound'])-Decimal('.0384506')
    span = Decimal('.0339974')
    score = 30+70*(span/gap).ln()/(span/Decimal('.000001')).ln()
    require(score.quantize(Decimal('.000001'),rounding=ROUND_FLOOR) == Decimal(str(verdict['score'])), 'score')
    tails(pairs, gamma, total, bound)
    bands(grid, total, moment, quadratic, bound)
    floor = central(grid['central'], total, moment, bound)
    print(f"L3  U={verdict['upper_bound']}  score={verdict['score']}  determinant floor={float(floor):.9g}")


if __name__ == '__main__':
    main()
