"""Import specific published numerical data, never execute upstream code."""
import argparse
import base64
import hashlib
import json
from pathlib import Path
import re
import sys
from urllib.request import urlopen

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from gsrim.pair_physics import DATA, DPASS_SHA, NLH_SHA, QUALITY_SHA

LIB = 'f20ddde3063bbad4f3528b11a279146707620df0'
PDF = 'https://tuhat.helsinki.fi/ws/portalfiles/portal/535768678/reppot_table_all.pdf'
PDF_SHA = '43533e765bb592bb5bdc8b866f8dd0622a76f06601a0c70c623251fd51fc8f86'


def fetch(raw):
    raw.mkdir(parents=True, exist_ok=True)
    if not (raw/'nlh.pdf').exists():
        with urlopen(PDF, timeout=90) as f:
            (raw/'nlh.pdf').write_bytes(f.read())
    dp = raw/'dpass'
    dp.mkdir(exist_ok=True)
    for path in ['LICENSE.txt', 'README.md', *(f'src/generated/dpass22/Z{i:02}.c' for i in range(1,93))]:
        dest = dp/('README.source.txt' if path=='README.md' else Path(path).name)
        if dest.exists():
            continue
        try:
            with urlopen(f'https://cdn.jsdelivr.net/gh/ir2-lab/libdedx@{LIB}/{path}', timeout=40) as f:
                payload = f.read()
        except OSError:
            with urlopen(f'https://api.github.com/repos/ir2-lab/libdedx/contents/{path}?ref={LIB}', timeout=40) as f:
                payload = base64.b64decode(json.load(f)['content'])
        dest.write_bytes(payload)


def nlh_rows(source):
    import pymupdf
    if hashlib.sha256(source.read_bytes()).hexdigest() != PDF_SHA:
        raise ValueError('Expected Helsinki March 2025 NLH supplemental tables')
    rows,quality = [],[]
    with pymupdf.open(source) as pdf:
        for page, p in enumerate(pdf):
            for col in ([1] if page == 0 else [0,1]):
                rect = pymupdf.Rect(306*col, 0, 306*(col+1), 850)
                lines = p.get_text(clip=rect, sort=True).splitlines()
                for j, line in enumerate(lines):
                    nums = re.findall(r'-?\d+\.\d{5}|-?\d+\.\d{2}|\d+', line)
                    if len(nums) == 7 and nums[0].isdigit() and nums[1].isdigit() and '.' in nums[2]:
                        quality.append(nums[-2:])
                        rows.append(nums[:5]+re.findall(r'-?\d+\.\d{5}', lines[j+1]))
    a = np.asarray(rows, dtype='<f8')
    if (a.shape != (4278,8) or not np.array_equal(a[:,:2], np.stack(np.triu_indices(92),axis=1)+1)
            or np.max(np.abs(a[:,2:5].sum(axis=1)-1.)) > 1.01e-5):
        raise ValueError('Invalid NLH row order or coefficient normalization')
    return a[:,2:].copy(), np.asarray(quality,dtype='<f8')


def dpass_rows(dp):
    rows = []
    for z in range(1,93):
        text = (dp/f'Z{z:02}.c').read_text('ascii')
        if f'dpass22_Z{z:02}_[93][121]' not in text:
            raise ValueError('DPASS ion index mismatch')
        values = re.findall(r'([+-]?\d+\.\d+e[+-]\d+)f', text)
        # Original literals are float32, promote only after rounding.
        rows.append(np.asarray(values, dtype='<f4').reshape(92,121))
    return np.asarray(rows, dtype='<f8')


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('raw', type=Path)
    ap.add_argument('--fetch', action='store_true')
    args = ap.parse_args()
    if args.fetch:
        fetch(args.raw)
    nlh,quality = nlh_rows(args.raw/'nlh.pdf')
    tables = [('nlh', nlh, NLH_SHA), ('nlh-quality',quality,QUALITY_SHA),
              ('dpass', dpass_rows(args.raw/'dpass'), DPASS_SHA)]
    for name, data, sha in tables:
        if hashlib.sha256(data.tobytes()).hexdigest() != sha:
            raise ValueError('Unexpected table contents: '+name)
    license_text = (args.raw/'dpass'/'LICENSE.txt').read_bytes()
    if hashlib.sha256(license_text).hexdigest() != 'b1bb0a70c6928a8f96dd0e386486a33c6f2ea306dcb8622f7fda7c6ed595ad0a':
        raise ValueError('Unexpected libdedx license')
    DATA.mkdir(exist_ok=True, parents=True)
    for name, data, sha in tables:
        target = DATA/(name+'.npy')
        if target.exists():
            previous = np.load(target, allow_pickle=False)
            if (previous.shape != data.shape or previous.dtype != data.dtype or
                    hashlib.sha256(previous.tobytes()).hexdigest() != sha):
                raise FileExistsError(f'Different existing table at {target}')
        else:
            np.save(target, data, allow_pickle=False)
        print(target, data.shape, sha)
    license_path = DATA/'libdedx-LICENSE.txt'
    if not license_path.exists():
        license_path.write_bytes(license_text)
    elif license_path.read_bytes() != license_text:
        raise FileExistsError(f'Different license at {license_path}')


if __name__ == '__main__':
    main()
