"""Replay the small finite tests without writing in this directory."""
from pathlib import Path
import os,sys,subprocess as sp,hashlib
D=Path(__file__).resolve().parent
if not __debug__:raise SystemExit('Keep assertions enabled')
for line in (D/'SHA256SUMS').read_text('utf8').splitlines():
    digest,name=line.split('  ',1)
    assert hashlib.sha256((D/name).read_bytes()).hexdigest()==digest,name
for p in sorted(D.glob('*.py')):
    if p.name=='verify.py': continue
    q=p.with_suffix('.txt')
    if p.name=='check.py':
        q=next((D/i for i in ['result.txt','results.txt','check.txt'] if (D/i).exists()))
    data=sp.check_output([sys.executable,'-I','-B','-X','utf8',p.name],cwd=D,env={**os.environ,'OPENBLAS_NUM_THREADS':'1'})
    if data.replace(b'\r\n',b'\n')!=q.read_bytes().replace(b'\r\n',b'\n'):
        raise SystemExit('Review output difference in '+p.name+' (including Python and library versions)')
    print('PASS',p.name)
print('Manifest and recorded finite cases matched. No general proof is certified by this test.')
