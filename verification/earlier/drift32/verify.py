"""Read the two raw histogram files. No third-party packages required."""
from pathlib import Path
from statistics import stdev
import sys

def summarize(files):
    counts = [0] * 501
    trajectories = []
    quarters = [0]*4
    for name in files:
        for line in Path(name).read_text().splitlines():
            row = list(map(int,line.split()))
            hist, blocks = row[:501],row[501:]
            assert len(blocks) == 4 and min(hist) >= 0
            n = sum(hist)
            net = sum((r-2)*c for r,c in enumerate(hist))
            assert n == 80000 and net == sum(blocks)
            trajectories.append(net/n)
            counts = [x+y for x,y in zip(counts,hist)]
            quarters = [x+y for x,y in zip(quarters,blocks)]
    assert len(trajectories) == len(files)*250
    n = sum(counts)
    total = sum(j*c for j,c in enumerate(counts))
    print('files', *[Path(f).name for f in files])
    print('trajectories',len(trajectories),'blocks',n,'sum r',total,
          'net',total-2*n,'drift',(total-2*n)/n)
    print('SE across trajectories', stdev(trajectories)/len(trajectories)**.5)
    print('by quarter', [4*x/n for x in quarters])
    print('largest r',max(j for j,c in enumerate(counts) if c))
    for lo,hi in [(0,1),(1,2),(2,3),(3,10),(10,20),(20,40),(40,501),(3,501)]:
        c = sum(counts[lo:hi])
        change = sum((r-2)*counts[r] for r in range(lo,hi))
        print(f'[{lo:2d},{hi:3d})  n={c:9d}  p={c/n:.9f}  contribution={change/n:+.9f}')

if __name__ == '__main__':
    files = sys.argv[1:] or [Path(__file__).with_name(f'h{n}.txt') for n in (48,64)]
    for file in files:
        summarize([file])
    if len(files)>1:
        summarize(files)
