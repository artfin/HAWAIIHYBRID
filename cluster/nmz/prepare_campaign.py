#!/usr/bin/env python3
"""Generate the bounded 300 K NMZ campaign; execute responses in driver.exe."""
from pathlib import Path
import re
import argparse

root = Path(__file__).resolve().parents[2]
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--max-steps', type=int, default=65536)
parser.add_argument('--suffix', default='')
parser.add_argument('--output', default='campaign')
args = parser.parse_args()
assert args.max_steps > 0
assert re.fullmatch(r'[a-zA-Z0-9_-]+', args.output)
assert not args.suffix or re.fullmatch(r'[a-zA-Z0-9_-]+', args.suffix)
out = root / 'cluster/nmz' / args.output
out.mkdir(exist_ok=True)
base = (root / 'cluster/nmz/pilot.conf').read_text()
cases = [
    ('baseline_check', {}),
    ('radius60', {'R0': 60., 'SAMPLER_RMAX': 60., 'NMZ_ESCAPE_RADIUS': 80.}),
    ('radius80', {'R0': 80., 'SAMPLER_RMAX': 80., 'NMZ_ESCAPE_RADIUS': 100.}),
    ('escape80', {'NMZ_ESCAPE_RADIUS': 80.}),
    ('halfstep', {'SAMPLING_TIME': 100., 'TORQUE_CACHE_LEN': 6, 'MAXTRAJECTORYLENGTH': 2 * args.max_steps}),
    ('tighttol', {'CVODE_TOLERANCE': '1e-9'}),
    ('longlag', {'NMZ_LAGS': 257}),
    ('finelag', {'NMZ_LAGS': 257, 'NMZ_LAG_STEP': 1000.}),
    ('triangular', {'NMZ_TRIANGULAR': 'true'}),
    ('cutoff64', {'NMZ_KMAX': 64}),
    ('torque1e7', {'TORQUE_LIMIT': '1e-7'}),
    ('baseline_full', {'TOTAL_TRAJECTORIES': 1048576, 'NITERATIONS': 16}),
]
manifest = []
for index, (name, changes) in enumerate(cases):
    is_full = name == 'baseline_full'
    name = 'nmz_' + name + ('_' + args.suffix if args.suffix else '')
    params = {'PROJECT_NAME': f'"run_{name}"', 'TOTAL_TRAJECTORIES': 131072,
              'NITERATIONS': 8, 'MAXTRAJECTORYLENGTH': args.max_steps, **changes}
    text = base
    for key, value in params.items():
        text, count = re.subn(rf'(?m)^(\s*{key}\s*=\s*).+$', rf'\g<1>{value}', text)
        assert count == 1, key
    k = int(changes.get('NMZ_KMAX', 48))
    lags = int(changes.get('NMZ_LAGS', 129))
    blocks = int(params['NITERATIONS'])
    assert blocks * lags * (2*k+1)**2 * 16 <= 512 * 1024**2
    traj = out / f'{name}.conf'
    proc = out / f'{name}-processing.conf'
    traj.write_text(text)
    commands = [f'&INPUT\n CALCULATION_TYPE = PROCESSING\n PROJECT_NAME = "run_{name}"\n&END\n&PROCESSING',
                f' READ_NMZ("run_{name}/connected.nmz")']
    tail = 192 if lags == 257 else 96
    commands += [f' NMZ_MEMORY({tail})', ' WRITE_NMZ("memory.txt")']
    def spectrum(channel, pressure, kind, mode='scalar', points=2001, epsilon='0.00001', suffix='', lo=-0.5, hi=0.5):
        label = f'R{channel-1}-{pressure:g}bar-{kind}-{mode}{suffix}.txt'
        commands.extend([f' NMZ_SPECTRUM({channel}, {pressure}, {lo}, {hi}, {points}, {epsilon}, "{kind}", "{mode}")',
                         f' WRITE_NMZ("{label}")', ' DROP()'])
    for channel in (1, 2, 6, 11):
        for pressure in (0.1, 0.3, 1.0):
            for kind in ('finite', 'impact'):
                spectrum(channel, pressure, kind)
    if is_full:
        for channel in (1, 2, 6, 11):
            spectrum(channel, 1., 'finite', points=8001, suffix='-widegrid', lo=-20., hi=20.)
        for channel in (1, 2):
            spectrum(channel, 1., 'finite', points=4001, suffix='-finegrid')
            spectrum(channel, 1., 'finite', epsilon='0.000001', suffix='-eps1e6')
            spectrum(channel, 1., 'finite', points=201, suffix='-matrixgrid')
            spectrum(channel, 1., 'finite', mode='matrix', points=201)
    commands += [' DROP()', ' NMZ_MEMORY(%d)' % (tail * 5 // 6)]
    for channel in (1, 2):
        spectrum(channel, 1., 'finite', suffix='-earliertail')
    commands += [' DROP2()', '&END', '']
    proc.write_text('\n'.join(commands))
    # Rank offset is 104729; spacing exceeds the entire 128-rank seed range.
    seed = 2100000000 + index * 20000000
    manifest.append(f'{name} {seed} {traj.relative_to(root)} {proc.relative_to(root)}')
(root / 'cluster/nmz' / (args.output + '.list')).write_text('\n'.join(manifest) + '\n')
print('12 ensembles; 2,490,368 trajectories; independent seed ranges; maximum 16 blocks')
