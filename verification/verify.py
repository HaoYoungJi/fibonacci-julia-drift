"""Reproduce both interval checks. No trajectory fits, downloads, or search."""
import argparse
import hashlib
import os
from pathlib import Path
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parent

def run():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('phase', nargs='?', default='all',
                   choices=['all', 'files', 'integer', 'limit', '32'])
    p.add_argument('--workers', type=int, default=4)
    p.add_argument('--bits', type=int, choices=[96,128,160,192,256,384], default=128)
    args = p.parse_args()
    if not __debug__ or os.environ.get('PYTHONOPTIMIZE') not in (None, '', '0'):
        p.error('Enable Python assertions.')
    if args.workers < 1:
        p.error('Choose a positive number of workers.')
    f=ROOT/'SHA256SUMS'
    if f.exists():
        lines=f.read_text().splitlines()
        if not lines:
            raise ValueError('Empty manifest')
        for line in lines:
            digest,name=line.split('  ',1)
            if hashlib.sha256((ROOT/name).read_bytes()).hexdigest()!=digest:
                raise ValueError('Digest mismatch for '+name)
        print('Matched',len(lines),'SHA-256 entries.',flush=True)
    elif args.phase=='files':
        raise FileNotFoundError(f)
    else:
        print('Source tree without release manifest. Skipping integrity check.',flush=True)
    env=dict(os.environ,PYTHONDONTWRITEBYTECODE='1',DRIFT32_BITS=str(args.bits))
    env.pop('DRIFT32_SEARCH',None)
    for phase,cmd in [('integer',['certificate/integer_test.py']),
                      ('limit',['certificate/run_review.py']),
                      ('32',['finite32/replay.py',str(args.workers)])]:
        if args.phase==phase or (args.phase=='all' and phase!='integer'):
            t=time.monotonic()
            subprocess.run([sys.executable,'-B','-u']+cmd,cwd=ROOT,env=env,check=True)
            print('Completed',phase,'in %.1f seconds'%(time.monotonic()-t),flush=True)
    if args.phase=='all':
        print('Both numerical checks passed. The analytical arguments require separate review.')

if __name__=='__main__':
    run()
